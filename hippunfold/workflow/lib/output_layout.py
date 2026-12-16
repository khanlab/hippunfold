"""
Find the surfaces, metrics and labels in the output folder of a hippunfold
run, of any version: v1.x writes them all to sub-*/surf under a hippunfold/
subfolder, with a space entity on the metrics, and densities such as 0p5mm;
v2.x writes them to sub-*/surf and sub-*/metric in the output folder itself,
with densities such as 8k. Used by hippunfold-surfqc.

Files are matched by their BIDS entities, so the order of entities does not
matter. Intermediate files kept by --notemp (with a desc entity, e.g.
desc-isosurf) are ignored.
"""

import re
from dataclasses import dataclass, field
from pathlib import Path

SURFACE_TYPES = ("midthickness", "inner", "outer")
UNFOLD_SPACES = ("unfold", "unfolded")
# preferred anatomical space of the surfaces, if several were written
SPACE_ORDER = ("corobl", "T1w", "T2w")
# preferred density, if several were written (the defaults of v2 and v1)
DENSITY_ORDER = ("native", "8k", "0p5mm")

_ENTITY = re.compile(r"^([a-zA-Z]+)-([a-zA-Z0-9.+]+)$")


def parse_name(path):
    """
    BIDS entities of a file name, with its suffix and extension, e.g.
    sub-01_hemi-L_den-8k_thickness.shape.gii ->
    ({'sub': '01', 'hemi': 'L', 'den': '8k'}, 'thickness', '.shape.gii')
    """
    name = Path(path).name
    stem, dot, ext = name.partition(".")
    parts = stem.split("_")
    entities = {}
    for part in parts[:-1]:
        m = _ENTITY.match(part)
        if not m:
            return None
        entities[m[1]] = m[2]
    return entities, parts[-1], dot + ext


@dataclass
class Surfaces:
    """The surfaces of one subject (and session), hemi, label and density"""

    subject: str
    session: str | None
    hemi: str
    label: str
    density: str
    space: str
    midthickness: Path
    inner: Path | None = None
    outer: Path | None = None
    unfold: Path | None = None
    metrics: dict = field(default_factory=dict)  # name -> .shape.gii
    subfields: Path | None = None  # .label.gii
    atlas: str | None = None
    coords_ap: Path | None = None
    coords_pd: Path | None = None
    generation: str = "v2"  # layout of the run, see Layout

    @property
    def subject_entities(self):
        ents = {"subject": self.subject}
        if self.session:
            ents["session"] = self.session
        return ents

    @property
    def subject_name(self):
        """e.g. sub-01_ses-1"""
        return f"sub-{self.subject}" + (f"_ses-{self.session}" if self.session else "")

    @property
    def key(self):
        return (self.subject, self.session, self.hemi, self.label, self.density)


@dataclass
class Layout:
    root: Path  # folder holding the sub-* folders
    version: str  # hippunfold version, as recorded in its config, or 'unknown'
    surfaces: list  # of Surfaces, one per subject, hemi, label and density
    generation: str = "v2"  # 'v1' (outputs under hippunfold/, metrics in surf/) or 'v2'

    @property
    def description(self):
        """e.g. 'hippunfold 1.5.2 (v1 layout)'"""
        version = "" if self.version == "unknown" else f" {self.version}"
        return f"hippunfold{version} ({self.generation} layout)"

    @property
    def densities(self):
        return sorted({s.density for s in self.surfaces})

    @property
    def subjects(self):
        return list(dict.fromkeys((s.subject, s.session) for s in self.surfaces))


def find_root(path):
    """
    The folder holding the sub-* folders of a hippunfold output folder: the
    folder itself (v2), its hippunfold/ subfolder (v1), or a folder given
    directly.
    """
    path = Path(path)
    for candidate in (path, path / "hippunfold"):
        if any(candidate.glob("sub-*/surf")) or any(candidate.glob("sub-*/ses-*/surf")):
            return candidate
    raise FileNotFoundError(
        f"No sub-*/surf folders found in {path} or {path / 'hippunfold'}; is this a "
        "hippunfold output folder?"
    )


def read_version(root):
    """The hippunfold version recorded in config/snakebids.yml, or 'unknown'"""
    import yaml

    for config in (
        root / "config" / "snakebids.yml",
        root.parent / "config" / "snakebids.yml",
    ):
        if not config.exists():
            continue
        try:
            with open(config) as f:
                cfg = yaml.safe_load(f) or {}
        except (OSError, yaml.YAMLError):
            continue
        version = cfg.get("plugins.version.version")
        if version is None:
            version = (cfg.get("parse_args") or {}).get("--version", {}).get("version")
        # development builds (e.g. some containers) record 0.0.0.dev0
        if version and not str(version).startswith("0.0.0"):
            return str(version)
    return "unknown"


def _subject_dirs(root):
    for sub in sorted(root.glob("sub-*")):
        if not sub.is_dir():
            continue
        sessions = sorted(p for p in sub.glob("ses-*") if p.is_dir())
        if sessions:
            yield from sessions
        else:
            yield sub


def _pick(options, order, wanted=None):
    if wanted:
        return wanted if wanted in options else None
    for o in order:
        if o in options:
            return o
    return min(options) if options else None


def scan(path, densities=None, space=None, atlas=None, participant_label=None):
    """
    Layout of the hippunfold outputs in path. densities is a list of
    densities to use, ['all'], or None for one per subject (native, 8k or
    0p5mm if written, else the first found). space chooses the anatomical
    space of the surfaces if several were written (default: corobl, T1w,
    then T2w). atlas chooses the subfield atlas (default: the first found).
    """
    root = find_root(path)
    found = {}  # (sub, ses, hemi, label, den) -> {space: {type: path}}
    unfold = {}
    metrics = {}  # (sub, ses, hemi, label, den) -> {name: path}
    coords = {}  # (sub, ses, hemi, label, den) -> {dir: path}
    subfields = {}  # (sub, ses, hemi, label, den) -> {atlas: path}

    for subdir in _subject_dirs(root):
        files = [p for d in ("surf", "metric") for p in (subdir / d).glob("*.gii")]
        for p in files:
            parsed = parse_name(p)
            if parsed is None:
                continue
            ents, suffix, ext = parsed
            if "sub" not in ents or "hemi" not in ents or "den" not in ents:
                continue
            if participant_label and ents["sub"] not in participant_label:
                continue
            key = (
                ents["sub"],
                ents.get("ses"),
                ents["hemi"],
                ents.get("label", "hipp"),
                ents["den"],
            )
            desc = ents.get("desc")
            if ext == ".surf.gii" and suffix in SURFACE_TYPES and desc is None:
                sp = ents.get("space")
                if sp in UNFOLD_SPACES:
                    if suffix == "midthickness":
                        unfold[key] = p
                else:
                    found.setdefault(key, {}).setdefault(sp, {})[suffix] = p
            elif ext == ".shape.gii" and suffix == "coords" and desc == "laplace":
                if ents.get("dir") in ("AP", "PD"):
                    coords.setdefault(key, {})[ents["dir"]] = p
            elif ext == ".shape.gii" and desc is None and "dir" not in ents:
                metrics.setdefault(key, {})[suffix] = p
            elif ext == ".label.gii" and suffix == "subfields":
                subfields.setdefault(key, {})[ents.get("atlas", "")] = p

    # densities to use, per subject
    by_subject = {}
    for key in found:
        by_subject.setdefault(key[:2], set()).add(key[4])
    chosen = {}
    for subj, dens in by_subject.items():
        if densities and densities != ["all"]:
            chosen[subj] = [d for d in densities if d in dens]
        elif densities == ["all"]:
            chosen[subj] = sorted(dens)
        else:
            chosen[subj] = [_pick(dens, DENSITY_ORDER)]

    surfaces = []
    label_order = {"hipp": 0, "dentate": 1}

    def order(k):
        sub, ses, hemi, label, den = k
        return (sub, str(ses), den, hemi, label_order.get(label, 9), label)

    for key in sorted(found, key=order):
        if key[4] not in chosen[key[:2]]:
            continue
        sp = _pick(set(found[key]), SPACE_ORDER, space)
        if sp is None or "midthickness" not in found[key][sp]:
            continue
        surf = found[key][sp]
        atlases = subfields.get(key, {})
        at = _pick(set(atlases), (), atlas) if atlases else None
        c = coords.get(key, {})
        surfaces.append(
            Surfaces(
                subject=key[0],
                session=key[1],
                hemi=key[2],
                label=key[3],
                density=key[4],
                space=sp,
                midthickness=surf["midthickness"],
                inner=surf.get("inner"),
                outer=surf.get("outer"),
                unfold=unfold.get(key),
                metrics=dict(sorted(metrics.get(key, {}).items())),
                subfields=atlases.get(at) if at is not None else None,
                atlas=at or None,
                coords_ap=c.get("AP") if len(c) == 2 else None,
                coords_pd=c.get("PD") if len(c) == 2 else None,
            )
        )
    v1 = root.name == "hippunfold" or any(
        s.metrics and all(p.parent.name == "surf" for p in s.metrics.values())
        for s in surfaces
    )
    for s in surfaces:
        s.generation = "v1" if v1 else "v2"
    return Layout(
        root=root,
        version=read_version(root),
        surfaces=surfaces,
        generation="v1" if v1 else "v2",
    )

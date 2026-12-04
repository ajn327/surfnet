from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional


# ---------------------------------------------------------------------------
# Errors
# ---------------------------------------------------------------------------

class PDBParseError(Exception):
    """Raised when the input file does not conform to the PDB format well
    enough to be read reliably. Always identifies the offending line."""

    def __init__(self, line_number: int, message: str, line_text: str = ""):
        self.line_number = line_number
        self.message = message
        self.line_text = line_text
        full = f"line {line_number}: {message}"
        if line_text:
            full += f"\n    {line_text.rstrip()}"
        super().__init__(full)


# ---------------------------------------------------------------------------
# Atomic radii
# ---------------------------------------------------------------------------
# Bondi (1964) van der Waals radii, Angstroms, extended with Rowland &
# Taylor (1996) and common values for metals/halogens found in PDB files.
# This is intentionally swappable: pass a different dict as `radius_table`
# to assign_radii() to reproduce, e.g., the original SURFNET table instead.

BONDI_RADII = {
    "H": 1.20, "HE": 1.40,
    "LI": 1.82, "BE": 1.53, "B": 1.92, "C": 1.70, "N": 1.55, "O": 1.52,
    "F": 1.47, "NE": 1.54,
    "NA": 2.27, "MG": 1.73, "AL": 1.84, "SI": 2.10, "P": 1.80, "S": 1.80,
    "CL": 1.75, "AR": 1.88,
    "K": 2.75, "CA": 2.31, "SC": 2.11, "MN": 1.73, "FE": 1.72,
    "CO": 1.72, "NI": 1.63, "CU": 1.40, "ZN": 1.39,
    "GA": 1.87, "GE": 2.11, "AS": 1.85, "SE": 1.90, "BR": 1.85, "KR": 2.02,
    "RB": 3.03, "SR": 2.49, "PD": 1.63, "AG": 1.72, "CD": 1.58,
    "IN": 1.93, "SN": 2.17, "SB": 2.06, "TE": 2.06, "I": 1.98, "XE": 2.16,
    "CS": 3.43, "BA": 2.68,
    "PT": 1.75, "AU": 1.66, "HG": 1.55, "TL": 1.96, "PB": 2.02,
    "U": 1.86,
}

# Fallback radius for an element not present in the table above (e.g. rare
# lanthanides/actinides or unidentifiable entries). SURFNET itself falls
# back to 1.50 A for "other" atoms; used here only as a last resort.
FALLBACK_RADIUS = 1.70


def radius_for_element(element: str, radius_table: dict = BONDI_RADII) -> float:
    """Look up a van der Waals radius for an element symbol (e.g. 'C',
    'ZN'). Falls back to FALLBACK_RADIUS for anything not in the table."""
    return radius_table.get(element.upper(), FALLBACK_RADIUS)


# ---------------------------------------------------------------------------
# Element inference
# ---------------------------------------------------------------------------
# Elements that commonly appear as the first two letters of a PDB atom
# name, used to disambiguate when the element field (columns 77-78) is
# blank, as is common in older files. This list is deliberately short:
# it covers what actually turns up in protein/nucleic-acid/ligand/ion
# entries, in the order two-letter symbols should be preferred over
# one-letter ones (e.g. "CA" as a calcium ion vs. "CA" as alpha-carbon
# is resolved using residue context, see infer_element()).
_TWO_LETTER_ELEMENTS = {
    "NA", "MG", "AL", "SI", "CL", "CA", "MN", "FE", "CO", "NI", "CU", "ZN",
    "BR", "SR", "CD", "SN", "SB", "TE", "CS", "BA", "PT", "AU", "HG", "TL",
    "PB",
}

# Standard single-letter elements that appear in protein/nucleic-acid atom
# names.
_ONE_LETTER_ELEMENTS = {"H", "C", "N", "O", "P", "S", "F", "I", "K", "B", "U", "W"}

# Residue names for monatomic ions, keyed by residue name -> element. When
# the residue name itself identifies a single-atom ion (the common case
# for HETATM ions in PDB files), this takes priority over guessing from
# the atom name, resolving cases like a "CA" atom name that is actually a
# calcium ion, not an alpha-carbon.
_ION_RESIDUE_ELEMENT = {
    "NA": "NA", "MG": "MG", "K": "K", "CA": "CA", "MN": "MN", "FE": "FE",
    "FE2": "FE", "CO": "CO", "NI": "NI", "CU": "CU", "CU1": "CU",
    "ZN": "ZN", "CL": "CL", "BR": "BR", "IOD": "I", "SR": "SR", "CD": "CD",
    "CS": "CS", "BA": "BA", "PT": "PT", "AU": "AU", "AU3": "AU", "HG": "HG",
    "TL": "TL", "PB": "PB", "LI": "LI", "AL": "AL",
}


def infer_element(atom_name: str, residue_name: str, is_hetatm: bool) -> str:
    """Infer an element symbol when columns 77-78 are blank.

    Rules, in order:
      1. If the residue is a known monatomic ion, use its element
         directly (resolves "CA" meaning calcium, not alpha-carbon).
      2. Strip the atom name's leading digit if present (e.g. "1HB" in
         some HETATM naming schemes), then strip leading spaces.
      3. If the first two letters form a known two-letter element and
         this is a HETATM record, use the two-letter element.
      4. Otherwise use the first non-blank letter as a one-letter
         element.
    """
    name = atom_name.strip()
    if not name:
        return "X"

    resname = residue_name.strip().upper()
    if is_hetatm and resname in _ION_RESIDUE_ELEMENT:
        return _ION_RESIDUE_ELEMENT[resname]

    # Atom names sometimes start with a digit (e.g. "1HD1"); the element
    # starts after it.
    if name[0].isdigit():
        name = name[1:]
    name = name.strip()
    if not name:
        return "X"

    two = name[:2].upper()
    if is_hetatm and two in _TWO_LETTER_ELEMENTS:
        return two

    one = name[0].upper()
    if one in _ONE_LETTER_ELEMENTS:
        return one

    # Last resort: two-letter guess even for ATOM records (rare), else X.
    if two in _TWO_LETTER_ELEMENTS:
        return two
    return "X"


# ---------------------------------------------------------------------------
# Data model
# ---------------------------------------------------------------------------

WATER_RESNAMES = {"HOH", "WAT", "H2O", "DOD", "TIP", "TIP3", "SOL"}


@dataclass
class Atom:
    serial: int
    name: str                 # raw, e.g. " CA "
    altloc: str                # "" if none
    resname: str
    chain_id: str
    resseq: int
    icode: str                # insertion code, "" if none
    x: float
    y: float
    z: float
    occupancy: float
    bfactor: float
    element: str               # inferred or read, upper-case, no spaces
    is_hetatm: bool
    model_num: int
    radius: float = 0.0        # filled in by assign_radii()

    @property
    def name_stripped(self) -> str:
        return self.name.strip()

    @property
    def coord(self):
        return (self.x, self.y, self.z)


@dataclass
class Residue:
    resname: str
    chain_id: str
    resseq: int
    icode: str
    atoms: list = field(default_factory=list)

    @property
    def is_water(self) -> bool:
        return self.resname.strip().upper() in WATER_RESNAMES

    @property
    def is_hetero(self) -> bool:
        return any(a.is_hetatm for a in self.atoms)

    @property
    def key(self):
        return (self.chain_id, self.resseq, self.icode)


@dataclass
class Chain:
    chain_id: str
    residues: list = field(default_factory=list)

    def __iter__(self):
        return iter(self.residues)


@dataclass
class Model:
    model_num: int
    chains: dict = field(default_factory=dict)  # chain_id -> Chain

    def __iter__(self):
        return iter(self.chains.values())

    def atoms(self):
        for chain in self.chains.values():
            for residue in chain.residues:
                for atom in residue.atoms:
                    yield atom


@dataclass
class UnitCell:
    a: float
    b: float
    c: float
    alpha: float
    beta: float
    gamma: float
    space_group: str
    z: Optional[int] = None


@dataclass
class Structure:
    source_path: str
    title: str = ""
    resolution: Optional[float] = None
    unit_cell: Optional[UnitCell] = None
    models: list = field(default_factory=list)  # list[Model], in file order

    def __iter__(self):
        return iter(self.models)

    @property
    def n_models(self) -> int:
        return len(self.models)

    def model(self, model_num: int) -> Model:
        for m in self.models:
            if m.model_num == model_num:
                return m
        raise KeyError(f"no MODEL {model_num} in structure")


# ---------------------------------------------------------------------------
# Parsing
# ---------------------------------------------------------------------------

def _parse_float(text: str, line_no: int, field_name: str, line: str) -> float:
    text = text.strip()
    try:
        return float(text)
    except ValueError:
        raise PDBParseError(
            line_no, f"could not parse {field_name} ({text!r}) as a number", line
        )


def _parse_int(text: str, line_no: int, field_name: str, line: str,
                default: Optional[int] = None) -> int:
    text = text.strip()
    if text == "":
        if default is not None:
            return default
        raise PDBParseError(line_no, f"missing required field {field_name}", line)
    try:
        return int(text)
    except ValueError:
        raise PDBParseError(
            line_no, f"could not parse {field_name} ({text!r}) as an integer", line
        )


def _parse_coordinate_record(line: str, line_no: int, model_num: int) -> Atom:
    """Parse a single ATOM/HETATM record using the fixed Brookhaven column
    layout. Raises PDBParseError on any field that doesn't fit the format."""

    if len(line) < 54:
        # Columns 31-54 (x, y, z) are the minimum required to do anything
        # useful; anything shorter than this is not a usable coordinate
        # record.
        raise PDBParseError(
            line_no,
            f"coordinate record is too short ({len(line)} characters, "
            f"need at least 54 for x/y/z)",
            line,
        )

    record_id = line[0:6].strip()
    is_hetatm = record_id == "HETATM"

    serial = _parse_int(line[6:11], line_no, "atom serial number", line)
    name = line[12:16]
    altloc = line[16:17].strip()
    resname = line[17:20].strip()
    chain_id = line[21:22].strip()
    resseq = _parse_int(line[22:26], line_no, "residue sequence number", line)
    icode = line[26:27].strip()

    x = _parse_float(line[30:38], line_no, "x-coordinate", line)
    y = _parse_float(line[38:46], line_no, "y-coordinate", line)
    z = _parse_float(line[46:54], line_no, "z-coordinate", line)

    # Occupancy and B-factor are frequently absent in minimal/processed
    # files; treat them as optional with documented defaults rather than
    # rejecting the file, since they don't affect geometry.
    if len(line) >= 60 and line[54:60].strip():
        occupancy = _parse_float(line[54:60], line_no, "occupancy", line)
    else:
        occupancy = 1.0
    if len(line) >= 66 and line[60:66].strip():
        bfactor = _parse_float(line[60:66], line_no, "B-factor", line)
    else:
        bfactor = 0.0

    # Element symbol, columns 77-78. Frequently blank in older files, in
    # which case it is inferred from the atom name (see infer_element).
    element_field = line[76:78].strip() if len(line) >= 78 else ""
    if element_field:
        element = element_field.upper()
    else:
        element = infer_element(name, resname, is_hetatm)

    return Atom(
        serial=serial,
        name=name,
        altloc=altloc,
        resname=resname,
        chain_id=chain_id,
        resseq=resseq,
        icode=icode,
        x=x, y=y, z=z,
        occupancy=occupancy,
        bfactor=bfactor,
        element=element,
        is_hetatm=is_hetatm,
        model_num=model_num,
    )


def _parse_cryst1(line: str, line_no: int) -> UnitCell:
    if len(line) < 54:
        raise PDBParseError(line_no, "CRYST1 record is too short", line)
    a = _parse_float(line[6:15], line_no, "unit cell a", line)
    b = _parse_float(line[15:24], line_no, "unit cell b", line)
    c = _parse_float(line[24:33], line_no, "unit cell c", line)
    alpha = _parse_float(line[33:40], line_no, "unit cell alpha", line)
    beta = _parse_float(line[40:47], line_no, "unit cell beta", line)
    gamma = _parse_float(line[47:54], line_no, "unit cell gamma", line)
    space_group = line[55:66].strip() if len(line) >= 66 else ""
    z_text = line[66:70].strip() if len(line) >= 70 else ""
    z_val = int(z_text) if z_text.isdigit() else None
    return UnitCell(a, b, c, alpha, beta, gamma, space_group, z_val)


def parse_pdb(path: str) -> Structure:
    """Strictly parse a PDB-format file into a Structure object.

    Keeps everything: all MODELs, all alternate locations, waters,
    ligands, ions, and hydrogens if present. Rejects (raises
    PDBParseError) if an ATOM/HETATM/CRYST1 record doesn't fit the
    expected fixed-column format.

    Missing CRYST1 or resolution lines are NOT errors (common in NMR
    files and minimal/processed structures) -- those fields are simply
    left as None/"".
    """
    structure = Structure(source_path=path)

    current_model_num = 1
    current_model: Optional[Model] = None
    seen_any_model_record = False
    title_lines = []
    line_no = 0

    def ensure_model_open():
        nonlocal current_model
        if current_model is None:
            current_model = Model(model_num=current_model_num)

    with open(path, "r") as fh:
        for line_no, raw_line in enumerate(fh, start=1):
            line = raw_line.rstrip("\n").rstrip("\r")
            if not line.strip():
                continue
            record_id = line[0:6].strip() if len(line) >= 6 else line.strip()

            if record_id == "HEADER":
                continue  # classification/date/ID code; not needed yet

            elif record_id == "TITLE":
                # Columns 11-80 hold (continued) title text.
                title_lines.append(line[10:80].strip() if len(line) > 10 else "")

            elif record_id == "REMARK":
                # "REMARK   2 RESOLUTION.    1.90 ANGSTROMS." is the
                # conventional resolution record. The remark number ("2")
                # is itself a valid float, so the value must be taken
                # from specifically after the "RESOLUTION." keyword, not
                # just the first numeric-looking token on the line.
                upper = line.upper()
                if len(line) > 11 and line[7:10].strip() == "2" and "RESOLUTION" in upper:
                    idx = upper.find("RESOLUTION")
                    tail = line[idx:].split()[1:]  # tokens after "RESOLUTION."
                    for tok in tail:
                        try:
                            structure.resolution = float(tok)
                            break
                        except ValueError:
                            continue

            elif record_id == "CRYST1":
                structure.unit_cell = _parse_cryst1(line, line_no)

            elif record_id == "MODEL":
                seen_any_model_record = True
                current_model_num = _parse_int(
                    line[10:14], line_no, "MODEL number", line, default=len(structure.models) + 1
                )
                if current_model is not None:
                    raise PDBParseError(
                        line_no, "MODEL record found before previous model was closed with ENDMDL", line
                    )
                current_model = Model(model_num=current_model_num)

            elif record_id == "ENDMDL":
                if current_model is None:
                    raise PDBParseError(line_no, "ENDMDL with no matching MODEL record", line)
                structure.models.append(current_model)
                current_model = None

            elif record_id in ("ATOM", "HETATM"):
                ensure_model_open()
                atom = _parse_coordinate_record(line, line_no, current_model.model_num)
                chain = current_model.chains.setdefault(atom.chain_id, Chain(atom.chain_id))
                if chain.residues and chain.residues[-1].key == (atom.chain_id, atom.resseq, atom.icode):
                    residue = chain.residues[-1]
                else:
                    residue = Residue(atom.resname, atom.chain_id, atom.resseq, atom.icode)
                    chain.residues.append(residue)
                residue.atoms.append(atom)

            elif record_id in ("TER", "END", "MASTER", "CONECT", "SEQRES",
                                "HELIX", "SHEET", "SSBOND", "ANISOU",
                                "COMPND", "SOURCE", "KEYWDS", "EXPDTA",
                                "AUTHOR", "REVDAT", "JRNL", "SCALE1",
                                "SCALE2", "SCALE3", "ORIGX1", "ORIGX2",
                                "ORIGX3", "DBREF", "FORMUL", "HET",
                                "HETNAM", "SITE", "CISPEP", "NUMMDL", "LINK"):
                # Recognized but intentionally not retained at this stage
                # (bonds/secondary structure were scoped out of the
                # reader for now).
                continue

            else:
                raise PDBParseError(
                    line_no, f"unrecognized record type {record_id!r}", line
                )

    if current_model is not None:
        if seen_any_model_record:
            # A MODEL was explicitly opened but never closed with ENDMDL.
            raise PDBParseError(
                line_no, "file ended with a MODEL that was never closed by ENDMDL", line
            )
        else:
            # No MODEL/ENDMDL records at all: a single-model file. All
            # ATOM/HETATM records were collected into one implicit model
            # via ensure_model_open(); close it out here.
            structure.models.append(current_model)

    if not structure.models:
        raise PDBParseError(line_no, "no ATOM or HETATM records found in file", "")

    structure.title = " ".join(t for t in title_lines if t).strip()

    return structure


# ---------------------------------------------------------------------------
# Radius assignment
# ---------------------------------------------------------------------------

def assign_radii(atoms, radius_table: dict = BONDI_RADII) -> None:
    """Set the .radius field on each atom in-place from its element,
    using `radius_table` (Bondi by default; pass a different dict, e.g.
    the original SURFNET table, to compare against that instead)."""
    for atom in atoms:
        atom.radius = radius_for_element(atom.element, radius_table)


# ---------------------------------------------------------------------------
# Post-read filtering
# ---------------------------------------------------------------------------
# SURFNET itself does none of this -- it leaves model/altloc/water choices
# to the user, who edits the PDB file or picks atom ranges by hand (see
# the surfnet.par INPUT FILE / atom-range options). Here the same choices
# are made explicit, overridable arguments instead, applied *after* a full,
# faithful parse, so nothing is silently lost on read.

def select_model(structure: Structure, model_num: Optional[int] = None) -> Model:
    """Pick one Model out of a (possibly multi-model, e.g. NMR) Structure.

    Default: the first model in the file, regardless of its MODEL number.
    Pass `model_num` to pick a specific one instead.
    """
    if model_num is None:
        return structure.models[0]
    return structure.model(model_num)


def select_altlocs(model: Model, mode: str = "highest_occupancy") -> list:
    """Resolve alternate-location conflicts and return a flat list of
    Atom objects to use.

    mode:
      "highest_occupancy" (default) - for each (chain, resseq, icode,
          atom name) position with more than one altloc, keep only the
          one with the highest occupancy value (ties broken by taking
          the altloc that sorts first, e.g. 'A' before 'B').
      "all" - keep every atom, altlocs included (useful if a later step
          wants to handle them itself).
      "first" - keep whichever altloc record appeared first in the file.
    """
    if mode == "all":
        return list(model.atoms())

    if mode not in ("highest_occupancy", "first"):
        raise ValueError(f"unknown altloc mode {mode!r}")

    best = {}  # (chain_id, resseq, icode, atom_name) -> Atom
    for atom in model.atoms():
        if not atom.altloc:
            key = (atom.chain_id, atom.resseq, atom.icode, atom.name)
            best[key] = atom
            continue
        key = (atom.chain_id, atom.resseq, atom.icode, atom.name)
        if key not in best:
            best[key] = atom
            continue
        if mode == "first":
            continue  # keep the one already stored
        existing = best[key]
        if atom.occupancy > existing.occupancy:
            best[key] = atom
        elif atom.occupancy == existing.occupancy and atom.altloc < existing.altloc:
            best[key] = atom

    return list(best.values())


def remove_waters(atoms: list) -> list:
    """Drop atoms belonging to water residues (HOH, WAT, etc.)."""
    return [a for a in atoms if a.resname.strip().upper() not in WATER_RESNAMES]


def get_working_atoms(
    structure: Structure,
    model_num: Optional[int] = None,
    altloc_mode: str = "highest_occupancy",
    keep_waters: bool = False,
    radius_table: dict = BONDI_RADII,
) -> list:
    """Apply the agreed default filtering pipeline and return a flat,
    radius-assigned list of Atom objects ready for surface/cavity
    geometry:

        1. select one model (default: first in file)
        2. resolve alternate locations (default: highest occupancy)
        3. drop waters (default: on); ligands and ions are always kept
        4. assign a van der Waals radius to every remaining atom

    Every step is overridable via the keyword arguments.
    """
    model = select_model(structure, model_num)
    atoms = select_altlocs(model, mode=altloc_mode)
    if not keep_waters:
        atoms = remove_waters(atoms)
    assign_radii(atoms, radius_table)
    return atoms

"""LCMS REAKCIÓANALITIKAI ALGORITMUS

Futás menete:

    mappa -> minta -> sav+amin SMILES a plate-ből -> termék SMILES a reakció-SMARTS-ból
    -> vegyületek -> csúcskeresés -> Excel

Fájl felépítése:

    1. Beállítások          útvonalak, küszöbök, adduktok, izotópok
    2. CDF beolvasás        MS, PDA, mintamappák, reakciószám
    3. Csúcskeresés         EIC, csúcsválasztás, intenzitás-kapu (1 m/z-re)
    4. Addukt / izotóp      bizonyíték-gyűjtés egy talált csúcshoz
    5. Vegyületek           mit keresünk, milyen ion-módban
    6. RT adatbázis         korábbi RT-k, eltérés-jelzés
    7. Kiértékelés          match_peaks: egy teljes reakció
    8. Excel                plate.xlsx be, results.xlsx ki
    9. Futtatás             run / process_sample
"""

import json
from collections import Counter, namedtuple
from dataclasses import dataclass, field
from itertools import product as iproduct
from math import comb
from pathlib import Path
from typing import Callable, Optional

import netCDF4 as nc
import numpy as np
from openpyxl import Workbook, load_workbook
from openpyxl.styles import PatternFill
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors
from rdkit.Chem import inchi as rdinchi
from scipy.io import netcdf_file
from scipy.signal import find_peaks


# ============================================================================
# 1. BEÁLLÍTÁSOK
# ============================================================================

# --- Útvonalak --------------------------------------------------------------

CDF_FOLDER      = Path(r"C:\Users\local_user\Downloads\cdf_files\Andi")
RESULTS_XL_PATH = Path(r"C:\Users\local_user\OneDrive\Asztali gép\Dokumentumok\egyetem\kutatas\excels\results_amidval_MA.xlsx")
PLATE_XL_PATH   = Path(r"C:\Users\local_user\OneDrive\Asztali gép\Dokumentumok\egyetem\kutatas\excels\MA_amide_val_plate.xlsx")
RT_DB_PATH      = Path(r"C:\Users\local_user\OneDrive\Asztali gép\Dokumentumok\egyetem\kutatas\rt_database\rt_database_MA.json")

# --- Csúcskeresés / azonosítás paraméterei -------------------------------------

@dataclass(frozen=True)
class DetectionParams:
    tolerance:            float = 0.3      # m/z ablak (+/-) az EIC-hez
    rt_window:            float = 0.1      # perc - ennyivel követheti az MS csúcs a PDA csúcsot
    pda_backing_min_frac: float = 0.3      # PDA-val alátámasztott jelölt minimum aránya a legerősebbhez képest
    min_intensity:        float = 100_000  # erős jel határa; az ennél gyengébb találat "gyenge jel"-ként jelölt (elfogadási alsó határ nincs)
    min_isotope_intensity: float = 1.0     # izotóp-envelope: ennél gyengébb csúcsokat eldobjuk (%)
    rt_db_min_tolerance:  float = 0.1      # perc - az RT-adatbázis ellenőrzésének minimális megengedett eltérése
    rt_db_sigma_factor:   float = 2.0      # a korábbi RT-k szórásának ennyiszerese a megengedett eltérés (ha nagyobb a minimumnál)


PARAMS = DetectionParams()

# --- Reakció-értékelés ------------------------------------------------------

MIN_PRODUCT_AREA_PCT = 5.0   # ennyi PDA terület% fölött SIKERES a reakció

# --- Kémiai konstansok ------------------------------------------------------

PROTON = 1.00728
H2O    = 18.010565   # kondenzációnál távozó víz (pl. aktivált sav = sav + HOAt - H2O)

ADDUCTS_POS = {
    "Na":     22.9892,   # [M+Na]+
    "K":      38.9632,   # [M+K]+
    "NH4":    18.0338,   # [M+NH4]+
    "ACN+H":  42.0338,   # [M+CH3CN+H]+  - acetonitril klaszter
    "ACN+Na": 64.0157,   # [M+CH3CN+Na]+
}
ADDUCTS_NEG = {
    "HCOO":   44.9982,   # [M+HCOO]-  - formiát addukt (hangyasavas mobil fázis)
    "CH3COO": 59.0139,   # [M+CH3COO]- - acetát addukt
    "Cl":     34.9689,   # [M+Cl]-
}
ISOTOPE_TABLE = {
    "Cl": (34.96885, 75.77, 36.96590, 24.23),
    "Br": (78.91834, 50.69, 80.91629, 49.31),
}


# ============================================================================
# 2. CDF BEOLVASÁS
# ============================================================================

# --- MS ---------------------------------------------------------------------

@dataclass
class MSRun:
    """Egy MS mérés (TIC+ vagy TIC-) nyers adata, scan-ekre bontva."""
    times:       np.ndarray   # scan retention time-ok (perc)
    masses:      np.ndarray   # az összes scan m/z értékei egymás után
    intensities: np.ndarray   # az összes scan intenzitás értékei egymás után
    scan_index:  np.ndarray   # hol kezdődik az i-edik scan a masses/intensities tömbben
    point_count: np.ndarray   # hány pontból áll az i-edik scan


def load_ms(filepath):
    ds = nc.Dataset(filepath, "r")
    ms = MSRun(
        times       = np.array(ds.variables["scan_acquisition_time"][:]) / 60.0,
        masses      = np.array(ds.variables["mass_values"][:]),
        intensities = np.array(ds.variables["intensity_values"][:]),
        scan_index  = np.array(ds.variables["scan_index"][:]),
        point_count = np.array(ds.variables["point_count"][:]),
    )
    ds.close()
    return ms


# --- PDA --------------------------------------------------------------------

def load_pda_peaks(filepath):
    try:
        with netcdf_file(filepath, "r", mmap=False) as ds:
            v = ds.variables
            retention_times = v["peak_retention_time"][:].copy()
            areas = v["peak_area"][:].copy()
            area_pcts = v["peak_area_percent"][:].copy()
            heights = v["peak_height"][:].copy()
    except Exception as e:
        print(f"A PDA csúcsokat nem lehetett beolvasni: {e}")
        return []

    peaks = []
    for rt_s, area, pct, ht in zip(retention_times, areas, area_pcts, heights):
        rt = float(rt_s) / 60.0 
        if rt <= 0:
            continue
        peaks.append({
            "rt":       rt,
            "area":     float(area),
            "area_pct": float(pct),
            "height":   float(ht),
        })
    return peaks


# --- Mintamappák ------------------------------------------------------------

def find_cdf_groups(folder):
    groups = {}
    for subfolder in folder.iterdir():
        if not subfolder.is_dir():
            continue
        files    = list(subfolder.glob("*.CDF"))
        positive = next((f for f in files if "Seg1Ev1" in f.name), None)
        negative = next((f for f in files if "Seg1Ev2" in f.name), None)
        pda      = next((f for f in files if "PDA"     in f.name), None)
        if all([positive, negative, pda]):
            groups[subfolder.name] = {
                "positive": positive,
                "negative": negative,
                "pda":      pda,
            }
    return groups


def extract_reaction_no(sample_name):
    base = sample_name.split("(")[0]  # 'AmideVal01(2-7994-1)' -> 'AmideVal01'
    digits = "".join(c for c in base if c.isdigit())
    if not digits:
        raise ValueError(f"Nem sikerült reakciószámot kinyerni ebből: '{sample_name}'")
    return str(int(digits))  # 'AmideVal01' -> '01' -> '1'

# ============================================================================
# 3. CSÚCSKERESÉS EGY m/z-RE
#    find_peak() = EIC -> csúcsválasztás
# ============================================================================

def get_eic(ms, target_mz, tolerance):
    """Extracted ion chromatogram: a target_mz +/- tolerance ablak összegzett
    intenzitása scanenként."""
    eic = np.zeros(len(ms.times))
    for i, (start, count) in enumerate(zip(ms.scan_index, ms.point_count)):
        scan_masses = ms.masses[start:start + count]
        scan_ints = ms.intensities[start:start + count]
        mask = np.abs(scan_masses - target_mz) <= tolerance
        eic[i] = scan_ints[mask].sum()
    return eic


def find_closest_pda(pda_peaks, ms_rt, rt_window):
    candidates = [(i, p) for i, p in enumerate(pda_peaks) if 0 < ms_rt - p["rt"] <= rt_window]
    if not candidates:
        return None, float("inf"), None
    closest_i, closest = min(candidates, key=lambda ip: ms_rt - ip[1]["rt"])
    return closest, ms_rt - closest["rt"], closest_i


def pick_peak_index(times, eic, pda_peaks, params):
    if eic.max() == 0:
        return None

    candidate_idx, _ = find_peaks(eic)

    if len(candidate_idx) == 0:
        return int(np.argmax(eic))

    shape_best = int(max(candidate_idx, key=lambda i: eic[i]))

    if pda_peaks:
        pda_backed = []
        for idx in candidate_idx:
            _, dist, _ = find_closest_pda(pda_peaks, times[idx], params.rt_window)
            if dist != float("inf"):
                pda_backed.append(idx)
        if pda_backed:
            best_backed = max(pda_backed, key=lambda i: eic[i])
            if eic[best_backed] >= params.pda_backing_min_frac * eic[shape_best]:
                return int(best_backed)

    return shape_best


def find_peak(ms, pda_peaks, target_mz, params):
    eic = get_eic(ms, target_mz, params.tolerance)
    peak_idx = pick_peak_index(ms.times, eic, pda_peaks, params)
    if peak_idx is None:
        return None
    return peak_idx, eic[peak_idx]


# megmondja, hogy pontosan milyen m/z-re nézte ezt (a csúcs scan-jében a
# legerősebb pont az ablakon belül)
def get_actual_mz(ms, peak_idx, target_mz, tolerance):
    start = ms.scan_index[peak_idx]
    count = ms.point_count[peak_idx]
    scan_masses = ms.masses[start:start + count]
    scan_ints = ms.intensities[start:start + count]
    mask = np.abs(scan_masses - target_mz) <= tolerance
    if mask.sum() == 0:
        return None

    windowed_masses = scan_masses[mask]
    windowed_ints = scan_ints[mask]
    best = np.argmax(windowed_ints)
    return float(windowed_masses[best])




# ============================================================================
# 4. ADDUKT ÉS IZOTÓP KERESÉS
# ============================================================================

AdductHit = namedtuple("AdductHit", "name mz rt intensity")


def try_adducts(ms, pda_peaks, neutral_mass, mode, params):
    adducts = ADDUCTS_POS if mode == "TIC+" else ADDUCTS_NEG
    hits = []
    for adduct_name, offset in adducts.items():
        adduct_mz = neutral_mass + offset
        found = find_peak(ms, pda_peaks, adduct_mz, params)
        if found:
            peak_idx, intensity = found
            measured_mz = get_actual_mz(ms, peak_idx, adduct_mz, params.tolerance)
            hits.append(AdductHit(adduct_name, measured_mz or adduct_mz, ms.times[peak_idx], intensity))
    return hits


def get_isotope_envelope(counts, min_relative_intensity=1.0):
    element_options = []
    for element, count in counts.items():
        if element not in ISOTOPE_TABLE or count <= 0:
            continue
        major_mass, major_abund, minor_mass, minor_abund = ISOTOPE_TABLE[element]
        p, q = major_abund / 100.0, minor_abund / 100.0
        shift_per_atom = minor_mass - major_mass
        options = [(k * shift_per_atom, comb(count, k) * (p ** (count - k)) * (q ** k))
                   for k in range(count + 1)]
        element_options.append(options)

    if not element_options:
        return [(0.0, 100.0)]

    # elemek közötti kombinációk összefésülése
    combined = {}
    for combo in iproduct(*element_options):
        shift = round(sum(c[0] for c in combo), 4)
        prob = 1.0
        for c in combo:
            prob *= c[1]
        combined[shift] = combined.get(shift, 0.0) + prob

    max_prob = max(combined.values())
    envelope = [(shift, round(prob / max_prob * 100, 1)) for shift, prob in combined.items()]
    envelope = [e for e in envelope if e[1] >= min_relative_intensity]
    envelope.sort(key=lambda x: x[0])
    return envelope


def try_isotopes(ms, pda_peaks, base_mz, envelope, params):
    hits = []
    for shift, rel_intensity in envelope:
        if shift == 0.0:
            continue
        iso_mz = base_mz + shift
        found = find_peak(ms, pda_peaks, iso_mz, params)
        if found:
            peak_idx, intensity = found
            hits.append((shift, rel_intensity, iso_mz, ms.times[peak_idx], intensity))
    return hits


# ============================================================================
# 5. VEGYÜLETEK
# ============================================================================

AMIDE_COUPLING = (
    "[CX3:1](=[O:2])[OX2H1,OX1-]."
    "[NX3;H2,H1;!$(N[C,S]=[O,S,N]);!$(N[N,O]):3]"
    ">>[C:1](=[O:2])[N:3]"
)


@dataclass(frozen=True)
class Species:
    label:          str                    # vegyület típusa (termék, sav, amin, stb.)
    plate_col:      Optional[int] = None   # bemeneti Excel melyik oszlopa tertalmazza
    smiles:         Optional[str] = None   # minden reakcióban ugyanaz a vegyület: fix SMILES
    ions:           tuple = ()             # (mód, m/z eltolás) párok: melyik módban milyen iont keresünk
    search_adducts: bool = True            # False: pl. eleve kation, nincs értelme adduktot keresni
    is_product:     bool = False           # pontosan egy vegyület lehet a termék
    counts_as_product: bool = False        # True = a PDA terület%-a a termékéhez adódik
    derived_from:   tuple = ()             # SMILES nélküli vegyület
    mass_delta:     float = 0.0            # származtatott vegyületnél ehhez adódik hozzá (pl. -H2O)
    transform:      Optional[Callable] = None   # szerkezetfüggő átalakítás a származtatott vegyülethez (lásd lent)
    reaction:       Optional[str] = None   # reakció-SMARTS: a SMILES a reaktánsokból generálódik (plate-oszlop nélkül)
    reactants:      tuple = ()             # a reaction reaktánsainak label-jei, a SMARTS sorrendjében


POS = ("TIC+", +PROTON)   # [M+H]+
NEG = ("TIC-", -PROTON)   # [M-H]-
CAT = ("TIC+", 0.0)       # eleve kation
AN  = ("TIC-", 0.0)       # eleeve anion

SPECIES = [
    # --- reakciónként változik ------------------
    Species("Amin",   plate_col=2, ions=(POS,)),
    Species("Sav",    plate_col=1, ions=(NEG,)),
    # a termék SMILES-ja nem a plate-ből jön: sav + amin -> reakció-SMARTS
    Species("Termék", reaction=AMIDE_COUPLING, reactants=("Sav", "Amin"),
            ions=(POS, NEG), is_product=True),

    # --- származtatott (nincs SMILES, a tömeg a fenti vegyületekből számolódik) ---

]


assert sum(s.is_product for s in SPECIES) == 1, "Pontosan egy vegyület legyen is_product=True"
assert all(not (s.derived_from and (s.smiles or s.plate_col is not None or s.reaction)) for s in SPECIES), \
    "Származtatott vegyületnek nem lehet SMILES-e, plate oszlopa vagy reakciója"
assert all(not (s.reaction and (s.smiles or s.plate_col is not None)) for s in SPECIES), \
    "Reakcióból generált vegyületnek nem lehet SMILES-e vagy plate oszlopa"
assert all(s.reactants for s in SPECIES if s.reaction), "A reakciónak meg kell adni a reaktánsokat"

PRODUCT_LABEL = next(s.label for s in SPECIES if s.is_product)

ION_TARGETS = {
    mode: [(s.label, offset) for s in SPECIES for m, offset in s.ions if m == mode]
    for mode in ("TIC+", "TIC-")
}

@dataclass(frozen=True)
class Compound:
    label:          str
    mol:            Optional[Chem.Mol]   # InChIKey-hez, UV-aktivitáshoz; None = származtatott vegyület
    neutral_mass:   float
    search_adducts: bool = True
    elements:       Counter = field(default_factory=Counter)   # elem -> darabszám, az izotóp-mintázathoz
    rt_key:         Optional[str] = None   # az RT adatbázis kulcsa
    uv_capable:     bool = False           # van-e aromás gyűrű (PDA-val megerősíthető-e)


def mol_from_smiles_safe(smiles, label):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        print(f"Érvénytelen SMILES ({label}): {smiles}")
    return mol


def element_counts(mol):
    return Counter(atom.GetSymbol() for atom in mol.GetAtoms())


def derive_compound(species, compounds):
    mass = species.mass_delta
    elements = Counter()
    for coef, parent in species.derived_from:
        mass += coef * compounds[parent].neutral_mass
        for element, n in compounds[parent].elements.items():
            elements[element] += coef * n

    if species.transform is not None:
        adjustment = species.transform([(coef, compounds[parent])
                                        for coef, parent in species.derived_from])
        if adjustment is None:
            return None
        delta_mass, delta_elements = adjustment
        mass += delta_mass
        for element, n in delta_elements.items():
            elements[element] += n

    parent_keys = [(coef, compounds[parent].rt_key) for coef, parent in species.derived_from]
    if all(key for _, key in parent_keys):
        parts = sorted(f"{coef}x{key}" for coef, key in parent_keys)
        rt_key = f"{species.label}|" + "|".join(parts)
    else:
        rt_key = None

    uv_capable = any(compounds[parent].uv_capable for _, parent in species.derived_from)

    return Compound(species.label, None, mass, species.search_adducts, elements, rt_key, uv_capable)


def mol_from_reaction(species, mols):
    """A reaktáns-molekulákból (mols: label -> Mol) legenerálja a terméket a species.reaction
    reakció-SMARTS-szal. None, ha a reakció nem megy le (egyik reaktáns sem illeszkedik).
    Ha több, szerkezetileg különböző termék jön ki (pl. diamin), az első kerül felhasználásra
    - az izomerek tömege azonos, így az azonosítást ez nem befolyásolja - de jelzi."""
    rxn = AllChem.ReactionFromSmarts(species.reaction)
    reactant_mols = tuple(mols[label] for label in species.reactants)

    unique = {}
    for products in rxn.RunReactants(reactant_mols):
        product = products[0]
        try:
            Chem.SanitizeMol(product)
        except Exception:
            continue
        unique.setdefault(Chem.MolToSmiles(product), product)

    if not unique:
        print(f"A reakció nem ment le ({species.label}): "
              + " + ".join(Chem.MolToSmiles(mols[label]) for label in species.reactants))
        return None
    if len(unique) > 1:
        print(f"Több lehetséges termék ({species.label}), az elsőt használom: " + " | ".join(unique))
    return next(iter(unique.values()))


def build_compounds(plate_smiles):
    """plate_smiles: label -> SMILES a plate.xlsx-ből (read_smiles_from_plate).
    Visszaadja: label -> Compound, vagy None, ha valamelyik SMILES érvénytelen
    vagy a termék nem generálható."""
    # 1. kör: SMILES-ből építhető vegyületek
    mols = {}
    for s in SPECIES:
        if s.derived_from or s.reaction:
            continue
        smiles = s.smiles if s.smiles else plate_smiles[s.label]
        mols[s.label] = mol_from_smiles_safe(smiles, s.label)

    if None in mols.values():
        return None

    # 1b. kör: reakcióból generált vegyületek (a reaktánsok már megvannak)
    for s in SPECIES:
        if s.reaction:
            mols[s.label] = mol_from_reaction(s, mols)

    if None in mols.values():
        return None

    compounds = {
        s.label: Compound(
            s.label, mols[s.label], Descriptors.ExactMolWt(mols[s.label]),
            s.search_adducts, element_counts(mols[s.label]),
            # a termék nem kerül az RT adatbázisba (minden reakció egyedi terméket ad)
            rt_key     = None if s.is_product else get_inchikey(mols[s.label]),
            uv_capable = rdMolDescriptors.CalcNumAromaticRings(mols[s.label]) > 0,
        )
        for s in SPECIES if not s.derived_from
    }

    # 2. kör: származtatott vegyületek (a szülők már megvannak)
    # (ha az átalakítás nem értelmezhető, vagy egy szülő hiányzik, a vegyület kimarad)
    for s in SPECIES:
        if s.derived_from and all(parent in compounds for _, parent in s.derived_from):
            derived = derive_compound(s, compounds)
            if derived is not None:
                compounds[s.label] = derived

    return compounds


# ============================================================================
# 6. RT ADATBÁZIS
# ============================================================================

# --- Fájl ---------------------------------------------------------------------

def load_rt_database(path):
    if path.exists():
        with open(path, "r", encoding="utf-8") as f:
            return json.load(f)
    return {}


def save_rt_database(rt_db, path):
    with open(path, "w", encoding="utf-8") as f:
        json.dump(rt_db, f, indent=2, ensure_ascii=False)


# --- Kulcsok ------------------------------------------------------------------

def get_inchikey(mol):
    if mol is None:
        return None
    try:
        key = rdinchi.MolToInchiKey(mol)
        return key if key else None
    except Exception:
        return None


def make_rt_keys(compounds):
    return {label: c.rt_key for label, c in compounds.items()}


# --- Ellenőrzés ---------------------------------------------------------------

def check_rt(rt_db, inchikey, ms_rt, reaction_no, params=PARAMS):
    entry = rt_db.get(inchikey)
    if not (entry and entry.get("observations")):
        return None, False

    # a jelenleg vizsgált reakció saját megfigyeléseit ki kell zárni az
    # összehasonlításból
    past_rts = [obs["rt"] for obs in entry["observations"]
                if obs.get("reaction_no") != reaction_no]
    if not past_rts:
        return None, False

    if len(past_rts) > 1:
        mean_rt = sum(past_rts) / len(past_rts)
        variance = sum((r - mean_rt) ** 2 for r in past_rts) / (len(past_rts) - 1)
        std_rt = variance ** 0.5
    else:
        mean_rt = sum(past_rts)
        std_rt = 0.0
    tolerance_rt = max(params.rt_db_min_tolerance, params.rt_db_sigma_factor * std_rt)
    return mean_rt, abs(ms_rt - mean_rt) > tolerance_rt


# --- Rögzítés -----------------------------------------------------------------

def is_trustworthy(uv_capable, envelope, has_pda, isotope_status):
    isotope_capable = len(envelope) > 1

    if not uv_capable and not isotope_capable:
        return True  # sosem lesz módja megerősítésre, ezért az m/z-találatot elfogadjuk
    return has_pda or isotope_status == "confirmed"


def record_rt(rt_db, inchikey, label, ms_rt, mode, sample_name, reaction_no):
    db_entry = rt_db.setdefault(inchikey, {"label_hint": label, "observations": []})
    db_entry["label_hint"] = label

    already_recorded = any(obs.get("reaction_no") == reaction_no
                           for obs in db_entry["observations"])
    if not already_recorded:
        db_entry["observations"].append({
            "rt": ms_rt,
            "mode": mode,
            "sample": sample_name,
            "reaction_no": reaction_no,
        })


# ============================================================================
# 7. KIÉRTÉKELÉS: EGY TELJES REAKCIÓ
#    Olvasási sorrend:
#      match_peaks()              a teljes reakció
#        detect_compound()        EGY vegyület EGY ion-módban (a lényegi logika)
#        best_product_detection() melyik találat számít a termék eredményének
# ============================================================================

# --- Eredmény-típusok ---------------------------------------------------------

@dataclass
class Detection:
    """Egy vegyület egy ion-módban (TIC+ vagy TIC-) talált jele."""
    label: str
    mode:  str
    rt:               Optional[float] = None   # MS csúcs RT (perc) - None = nem találtuk
    mz:               Optional[float] = None
    adduct:           Optional[str]   = None   # melyik addukt(ok) láttak
    found_via_adduct: bool            = False  # True = a tiszta [M+H]+/[M-H]- NEM volt meg
    pda_rt:           Optional[float] = None
    area_pct:         Optional[float] = None   # a hozzá illő PDA csúcs terület%-a
    rt_diff:          Optional[float] = None   # MS - PDA RT különbség (másodperc)
    isotope_status:   str             = "not_applicable"  # confirmed / not_confirmed / not_applicable
    rt_db_expected:   Optional[float] = None
    rt_db_flagged:    bool            = False
    intensity:        Optional[float] = None   # az elsődleges ion (addukt-fallbacknél az addukt) csúcsmagassága
    weak_signal:      bool            = False  # True = a csúcs az erős küszöb (min_intensity) alatt van

    @property
    def found(self):
        return self.rt is not None

    @property
    def has_pda(self):
        return self.pda_rt is not None


@dataclass
class ReactionResult:
    detections:       list = field(default_factory=list)   # [Detection, ...]
    product:          Optional[Detection] = None            # a termék legjobb PDA-val alátámasztott találata
    counted:          list = field(default_factory=list)   # a termékhez beszámított (counts_as_product) vegyületek legjobb találatai
    rt_db_mismatches: list = field(default_factory=list)   # label-ek, amiknél az RT eltér a korábbiaktól
    pda_peaks:        list = field(default_factory=list)   # a mérés összes PDA csúcsa (az ismeretlenek összesítéséhez)

    @property
    def counted_detections(self):
        parts = [d for d in [self.product, *self.counted] if d is not None]
        seen, unique = set(), []
        for det in parts:
            if det.pda_rt in seen:
                continue
            seen.add(det.pda_rt)
            unique.append(det)
        return unique

    @property
    def total_area_pct(self):
        detections = self.counted_detections
        return sum(d.area_pct for d in detections) if detections else None

    @property
    def weak_signal(self):
        """True, ha a döntést adó találatok bármelyike gyenge jelű."""
        return any(d.weak_signal for d in self.counted_detections)


# --- Egy vegyület, egy ion-mód ------------------------------------------------

def detect_compound(ms, pda_peaks, compound, target_mz, mode, envelope, params=PARAMS):
    """Megkeresi a vegyületet, és összeszedi a hozzá tartozó bizonyítékokat.

    1. elsődleges ion ([M+H]+ / [M-H]-)   -> RT, m/z
    2. addukt (fallback vagy megerősítés)
    3. PDA csúcs az RT-hez                -> terület%
    4. izotóp-megerősítés
    """
    det = Detection(label=compound.label, mode=mode)

    # 1) elsődleges ion
    found = find_peak(ms, pda_peaks, target_mz, params)
    if found:
        peak_idx, intensity = found
        det.rt = ms.times[peak_idx]
        det.intensity = float(intensity)
        det.mz = get_actual_mz(ms, peak_idx, target_mz, params.tolerance)

    # 2) addukt-keresés
    if compound.search_adducts:
        search_mass = compound.neutral_mass
        if det.found and det.mz is not None:
            search_mass = det.mz - PROTON if mode == "TIC+" else det.mz + PROTON
        adduct_hits = try_adducts(ms, pda_peaks, search_mass, mode, params)
        if adduct_hits:
            if not det.found:
                best = max(adduct_hits, key=lambda h: h.intensity)
                det.rt, det.mz = best.rt, best.mz
                det.intensity = float(best.intensity)
                det.adduct = best.name
                det.found_via_adduct = True
            else:
                det.adduct = ", ".join(h.name for h in adduct_hits)

    if not det.found:
        return det

    # gyenge jel: a csúcs az erős küszöb (min_intensity) alatt van - a találat
    # marad, de ellenőrizendő
    det.weak_signal = det.intensity < params.min_intensity

    # 3) PDA csúcs
    closest_pda, closest_dist, _ = find_closest_pda(pda_peaks, det.rt, params.rt_window)
    if closest_pda:
        det.pda_rt = closest_pda["rt"]
        det.area_pct = closest_pda["area_pct"]
        det.rt_diff = closest_dist * 60

    # 4) izotóp-megerősítés
    if len(envelope) <= 1 or det.mz is None:
        det.isotope_status = "not_applicable"
    else:
        iso_hits = try_isotopes(ms, pda_peaks, det.mz, envelope, params)
        det.isotope_status = "confirmed" if iso_hits else "not_confirmed"

    return det


# --- Melyik találat a "termék eredménye" -------------------------------------

def is_strong_evidence(det):
    """Erős a bizonyíték, ha a tiszta [M+H]+/[M-H]- ion megvan, VAGY az izotóp-
    mintázat megerősítette. Gyenge, ha csak addukt alapján találtuk meg, és az
    izotóp sem erősítette meg (vagy nincs izotóp-mintázat, amivel lehetne)."""
    return (not det.found_via_adduct) or det.isotope_status == "confirmed"


def evidence_rank(det):
    """Rendezési kulcs két szinttel:
    1) erős bizonyíték mindig megelőzi a gyengét - egy csak-addukt, meg nem erősített
       találat nem győzhet le egy közvetlen vagy izotóppal megerősített találatot,
       akármekkora PDA terület%-hoz tartozik;
    2) szinten belül a nagyobb PDA terület% nyer; azonos terület%-nál a közvetlen
       ion, majd az izotóppal megerősített az erősebb."""
    return (is_strong_evidence(det), det.area_pct,
            not det.found_via_adduct, det.isotope_status == "confirmed")


def best_detection(detections, label):
    """Az adott vegyület legjobb találata (TIC+ / TIC- között). Csak PDA-val
    alátámasztott találat számít. A sorrendet lásd evidence_rank; ha az is
    egyenlő, az előbbi (TIC+) marad. Ha csak gyenge találat van, az is visszaadódik."""
    candidates = [d for d in detections if d.label == label and d.has_pda]
    return max(candidates, key=evidence_rank, default=None)


def best_product_detection(detections):
    return best_detection(detections, PRODUCT_LABEL)


# --- A teljes reakció ---------------------------------------------------------

def match_peaks(files, compounds, rt_db, sample_name, reaction_no, params=PARAMS):
    pda_peaks = load_pda_peaks(files["pda"])

    envelopes = {label: get_isotope_envelope(c.elements, params.min_isotope_intensity)
                 for label, c in compounds.items()}
    rt_keys = make_rt_keys(compounds)

    detections = []

    for mode, ms_file in [("TIC+", files["positive"]), ("TIC-", files["negative"])]:
        ms = load_ms(ms_file)

        for label, ion_offset in ION_TARGETS[mode]:
            if label not in compounds:   # származtatott vegyület, ami ebben a reakcióban nem értelmezhető
                continue
            compound = compounds[label]
            det = detect_compound(ms, pda_peaks, compound, compound.neutral_mass + ion_offset,
                                  mode, envelopes[label], params)

            rt_key = rt_keys[label]
            if det.found and label != PRODUCT_LABEL and rt_key and rt_db is not None:
                det.rt_db_expected, det.rt_db_flagged = check_rt(rt_db, rt_key, det.rt, reaction_no, params)
                if is_trustworthy(compound.uv_capable, envelopes[label], det.has_pda, det.isotope_status) and not det.rt_db_flagged:
                    record_rt(rt_db, rt_key, label, det.rt, mode, sample_name, reaction_no)

            detections.append(det)

    # összesítés: mely vegyületek RT-je tér el bármelyik módban
    mismatches = sorted({d.label for d in detections if d.rt_db_flagged})

    # a termékhez beszámított vegyületek (SPECIES: counts_as_product=True)
    counted_labels = [s.label for s in SPECIES if s.counts_as_product]
    counted = [d for d in (best_detection(detections, label) for label in counted_labels)
               if d is not None]

    return ReactionResult(
        detections=detections,
        product=best_product_detection(detections),
        counted=counted,
        rt_db_mismatches=mismatches,
        pda_peaks=pda_peaks,
    )


# ============================================================================
# 8. EXCEL
# ============================================================================

# --- Plate (bemenet) ----------------------------------------------------------

def read_smiles_from_plate(plate_xl_path, reaction_no):
    """label -> SMILES a reakcióhoz, a SPECIES lista plate_col oszlopai alapján."""
    wb = load_workbook(filename=plate_xl_path)
    ws = wb.active

    reaction_no = int(reaction_no)

    for row in ws.iter_rows(min_row=2, values_only=True):
        if row[0] == reaction_no:  # B = index 1 (a reakciószám oszlopa)
            return {s.label: row[s.plate_col] for s in SPECIES if s.plate_col is not None}

    raise ValueError(f"A reakció ({reaction_no}) nem található a táblázatban.")


# --- Eredmények (kimenet) -----------------------------------------------------

HEADERS = [
    "Sorszám",
    "Termék megtalálva",
    "Reakció eredménye",
    "Termék terület %",
    "Termék azonosítás",
    "Izotóppal megerősítve",
    "RT adatbázis egyezés (összes vegyület)",
    "Beszámított terület % (termék + átalakult)",
    "Jel erőssége",
]

STRONG_SIGNAL_TEXT = "erős"
WEAK_SIGNAL_TEXT   = "gyenge jel - ellenőrizendő"
WEAK_SIGNAL_FILL   = PatternFill("solid", fgColor="FFF2CC")

ISOTOPE_TEXT = {
    "confirmed":      "Igen",
    "not_confirmed":  "Nem",
    "not_applicable": "nincs izotóp mintázat",
}


def already_processed(reaction_no, results_xl_path):
    if not results_xl_path.exists():
        return False
    wb = load_workbook(filename=results_xl_path)
    ws = wb.active
    for row in ws.iter_rows(min_row=2, max_col=1, values_only=True):
        if str(row[0]) == reaction_no:
            return True
    return False


def verdict_of(result):
    """SIKERES, ha a termék (és a hozzá beszámított vegyületek) PDA-val alátámasztott
    összesített terület%-a eléri a küszöböt."""
    total = result.total_area_pct
    if total is not None and total >= MIN_PRODUCT_AREA_PCT:
        return "SIKERES"
    return "SIKERTELEN"


def peak_table(result):
    """A reakció csúcsai: [(név, RT perc, terület%), ...], terület% szerint csökkenő
    sorrendben - a megtalált vegyületek és az ismeretlen (egyik vegyülethez sem
    rendelt) PDA csúcsok. Ha több vegyület ugyanarra a PDA csúcsra esik, egy
    sorban szerepelnek (a terület% így nem számolódik duplán). Az ismeretlen
    csúcsok szűrés nélkül mind bekerülnek. A végén jönnek azok, amik az MS-ben
    megvannak, de PDA csúcs nincs hozzájuk (terület% = None)."""
    by_pda = {}        # pda_rt -> [area_pct, [label, ...]]
    without_pda = []   # (label, ms_rt, None)

    for sp in SPECIES:
        best = best_detection(result.detections, sp.label)
        if best is not None:
            by_pda.setdefault(best.pda_rt, [best.area_pct, []])[1].append(sp.label)
        else:
            seen = [d for d in result.detections if d.label == sp.label and d.found]
            if seen:
                without_pda.append((sp.label, float(seen[0].rt), None))

    rows = [(" + ".join(labels), float(rt), pct) for rt, (pct, labels) in by_pda.items()]
    rows += [("ismeretlen", p["rt"], p["area_pct"]) for p in result.pda_peaks
             if p["rt"] not in by_pda]
    rows.sort(key=lambda r: -r[2])
    return rows + without_pda


PEAKS_SHEET = "Csúcsok"


def write_peak_sheet(wb, result, reaction_no):
    """Reakciónként egy sor; minden csúcs saját 3 oszlopot kap (név, RT, terület%).
    A fejléc a legtöbb csúcsot tartalmazó sorhoz igazodva bővül."""
    ws = wb[PEAKS_SHEET] if PEAKS_SHEET in wb.sheetnames else wb.create_sheet(PEAKS_SHEET)

    if ws["A1"].value is None:
        ws.cell(row=1, column=1, value="Sorszám")

    row = [int(reaction_no)]
    for n, (name, rt, pct) in enumerate(peak_table(result), start=1):
        headers = (f"Csúcs {n}", f"RT {n} (min)", f"Terület {n} (%)")
        for k, header in enumerate(headers):
            col = 2 + 3 * (n - 1) + k
            if ws.cell(row=1, column=col).value is None:
                ws.cell(row=1, column=col, value=header)
        row += [name, round(rt, 2), None if pct is None else round(pct, 1)]

    ws.append(row)


def identification_of(product):
    """Hogyan azonosítottuk a terméket (a tiszta ion vagy csak addukt alapján)."""
    if product is None:
        return None
    if product.found_via_adduct:
        # a tiszta [M+H]+/[M-H]- iont NEM találta meg - kizárólag addukt(ok)
        # alapján azonosította a terméket
        return f"CSAK addukt ({product.adduct})"
    if product.adduct:
        # a tiszta iont megtalálta, az addukt csak extra megerősítés
        return f"közvetlen ion (+ addukt: {product.adduct})"
    return "közvetlen ion"


def excel_output(result, reaction_no, results_xl_path):
    """result: matching.ReactionResult"""
    if results_xl_path.exists():
        wb = load_workbook(filename=results_xl_path)
    else:
        wb = Workbook()

    ws = wb.active
    ws.title = "Összesítés"

    # a hiányzó fejlécek pótlása (egy régebbi eredményfájl az új oszlopokkal is bővül)
    for col, header in enumerate(HEADERS, start=1):
        if ws.cell(row=1, column=col).value is None:
            ws.cell(row=1, column=col, value=header)

    product = result.product

    if result.rt_db_mismatches:
        rt_db_status = "ELTÉR: " + ", ".join(result.rt_db_mismatches)
    else:
        rt_db_status = "minden egyezik"

    isotope_status = product.isotope_status if product else "not_applicable"

    if product is None:
        signal_text = None
    else:
        signal_text = WEAK_SIGNAL_TEXT if result.weak_signal else STRONG_SIGNAL_TEXT

    # összetétel, ha van beszámított vegyület
    if result.counted:
        area_breakdown = " + ".join(f"{d.label} {d.area_pct:.1f}" for d in result.counted_detections)
    else:
        area_breakdown = None

    ws.append([
        int(reaction_no),
        "Igen" if product else "Nem",
        verdict_of(result),
        result.total_area_pct,
        identification_of(product),
        ISOTOPE_TEXT.get(isotope_status, "nincs izotóp mintázat"),
        rt_db_status,
        area_breakdown,
        signal_text,
    ])

    if signal_text == WEAK_SIGNAL_TEXT:
        ws.cell(row=ws.max_row, column=len(HEADERS)).fill = WEAK_SIGNAL_FILL

    write_peak_sheet(wb, result, reaction_no)

    wb.save(results_xl_path)


# ============================================================================
# 9. FUTTATÁS
# ============================================================================

def process_sample(sample_name, files, rt_db, results_xl_path, plate_xl_path, rt_db_path):
    reaction_no = extract_reaction_no(sample_name)

    if already_processed(reaction_no, results_xl_path):
        print(f"Már feldolgozva, kihagyva: {sample_name}")
        return

    # 1) mit keresünk: a SPECIES lista
    plate_smiles = read_smiles_from_plate(plate_xl_path, reaction_no)
    compounds = build_compounds(plate_smiles)
    if compounds is None:
        print(f"Kihagyva (érvénytelen SMILES): {sample_name}")
        return

    # 2) hol van meg a mérésben (MS + PDA + RT adatbázis)
    print(f"\nFeldolgozás: {sample_name}")
    result = match_peaks(files, compounds, rt_db, sample_name, reaction_no)

    # 3) eredmény mentése
    excel_output(result, reaction_no, results_xl_path)
    save_rt_database(rt_db, rt_db_path)
    print(f"Kész: {sample_name}")


def run(cdf_folder, results_xl_path, plate_xl_path, rt_db_path):
    groups = find_cdf_groups(cdf_folder)

    if not groups:
        print("Nem található teljes CDF csoport.")
        return

    rt_db = load_rt_database(rt_db_path)

    for sample_name, files in groups.items():
        try:
            process_sample(sample_name, files, rt_db, results_xl_path, plate_xl_path, rt_db_path)
        except Exception as e:
            # egy hibás/váratlan formátumú mappa (pl. rossz reakciószám, hiányzó
            # plate-bejegyzés, sérült CDF) ne állítsa le az egész batch futást -
            # inkább jelezze és lépjen tovább a következő mintára
            print(f"HIBA ({sample_name}): {e} - kihagyva.")


if __name__ == "__main__":
    run(
        cdf_folder      = CDF_FOLDER,
        results_xl_path = RESULTS_XL_PATH,
        plate_xl_path   = PLATE_XL_PATH,
        rt_db_path      = RT_DB_PATH,
    )
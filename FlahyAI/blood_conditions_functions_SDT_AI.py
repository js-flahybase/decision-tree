"""
Condition Evaluator Engine
==========================
 
Reads patient lab values (from a CSV) and evaluates a set of clinical
"Significant Pattern" / "Early Pattern" rules, one function per
condition, following the template:
 
    def evaluate_<condition>(labs, patient):
        # 2. Pull values from labs / patient
        some_value = labs.get("some_value")
        # 3. Check if values are abnormal
        some_flag = is_elevated(some_value, SOME_THRESHOLD)
        # 4. Decide category
        if <strong combination met>:
            category = "Significant Pattern"
        elif <lighter combination met>:
            category = "Early Pattern"
        else:
            category = ""
        return [{
            "Condition": "<Condition Name>",
            "Category": category
        }]

 
CSV INPUT FORMAT
-----------------
The input CSV is expected to have one row per patient, with lab test
names as columns (snake_case, see LAB_KEYS below) plus optional patient
columns: patient_id, sex ("M"/"F"), age.
 
Example columns:
    patient_id, sex, age, fasting_glucose, hba1c, tsh, free_t4, ...
 
THRESHOLDS
-----------------
All numeric thresholds used by the evaluators below are loaded from an
external JSON file (a lab-specific thresholds.json, required, no default)
rather than being hardcoded in this file. This lets clinical thresholds
be tuned/reviewed per lab without touching the code. See _load_thresholds().
 
Run:
    python blood_functions.py input.csv output.csv [thresholds.json]

"""

import csv
import functools
import json
import os
import sys
from typing import Optional, Dict, Any, List

# family_history/past_history/symptoms are passed in directly by the
# caller (e.g. a model's tool-call, which selects matching terms from
# blood_conditions_user_context.json's vocab itself, enforced by that
# tool's schema) - this script does no vocab matching of its own.
#
# USER_CONTEXT below is read only to populate each evaluate_*_schema's
# enum lists at import time, straight from the JSON - never copied into
# the schemas as frozen literals, so editing the JSON changes what every
# schema offers without touching this file again.
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

with open(os.path.join(SCRIPT_DIR, "blood_conditions_user_context.json")) as f:
    USER_CONTEXT = json.load(f)

# ---------------------------------------------------------------------------
# 1. Generic helpers & Domain mapping
# ---------------------------------------------------------------------------

# kept live (unlike the rest of the CLI-only tail below) so the dispatcher can tag a
# condition's result with its domain the same way the CLI's results assembly did.
CONDITION_DOMAINS = {
    "Type 2 Diabetes": "Endocrine Health",
    "Hypothyroidism": "Endocrine Health",
    "Maturity-Onset Diabetes of the Young": "Endocrine Health",
    "Hyperthyroidism": "Endocrine Health",
    "Coronary Artery Disease": "Cardiac Health",
    "Asthma": "Respiratory Health",
    "Rhinitis": "Respiratory Health",
    "NAFLD": "Digestive Health",
    "Inflammatory Bowel Disease": "Digestive Health",
    "Hereditary Hemochromatosis": "Digestive Health",
    "Eczema": "Skin Health",
    "Atopic Dermatitis": "Skin Health",
    "Prostate Cancer": "Cancer",
    "Celiac Disease": "Immune Health",
    "Gilbert's Syndrome": "kidney and Metabolic Health"
}


INSUFFICIENT_DATA = "Insufficient Data"  # none of this condition's labs were provided - not the same as a tested-negative "Typical"


# kept live (unlike the rest of the CLI-only tail below) - used by enrich_result()
# so Snapshot Category comes from the function's own output, not a separate step.
def _map_category_message(category: str, all_markers: str = "") -> str:
    if category in ("Significant Pattern", "Early Pattern"):
        return "To discuss with General Practitioner"
    elif category == "Elevated susceptibility":
        return "Worth acting on for prevention"
    elif category == INSUFFICIENT_DATA:
        return "Not enough data to assess - testing recommended"
    # elif category == "Typical" and all_markers.strip():
    #     return "Worth acting on for prevention"
    else:
        return "Typical - nothing to act on"


# =============================================================================
# Per-result enrichment (Domain/Blood Marker(s)/All Blood Marker(s)/Snapshot
# Category) - this used to only happen in the CLI's now-dead process_csv
# loop. Kept here, applied via with_enrichment() below, so every evaluate_*'s
# OWN return value is already the fully enriched result - no separate step
# needed wherever evaluate_* gets called from. Triggering PRS/RSID_m/
# Pathogenicity_m/Elevation_p/Threshold_p stay blank placeholders here (same
# as the CLI's own output) since this script has no genetics.
# =============================================================================

VISIBLE_TRIGGER_CATEGORIES = {"Significant Pattern", "Early Pattern", "Elevated susceptibility"}


def enrich_result(entry):
    condition = entry["Condition"]
    category = entry.get("Category", "")
    entry["Domain"] = CONDITION_DOMAINS.get(condition, "General Health")
    entry["Blood Marker(s)"] = entry.get("TriggeredValues", "") if category in VISIBLE_TRIGGER_CATEGORIES else ""
    entry["All Blood Marker(s)"] = entry.get("TriggeredValues") or entry.get("PartialTriggered") or ""
    entry["Snapshot Category"] = _map_category_message(category, entry["All Blood Marker(s)"])
    entry.setdefault("DNA Marker(s)", "")
    entry.setdefault("Triggering PRS", "")
    entry.setdefault("RSID_m", "")
    entry.setdefault("Pathogenicity_m", "")
    entry.setdefault("Elevation_p", "")
    entry.setdefault("Threshold_p", "")
    entry.setdefault("APOE_Status", "")
    entry.setdefault("HLA_Allele", "")
    return entry


def with_enrichment(fn):
    """Wraps an evaluate_* function so its return value is already enriched -
    nothing calling evaluate_* needs to know enrich_result exists at all."""
    @functools.wraps(fn)
    def wrapped(*args, **kwargs):
        return [enrich_result(entry) for entry in fn(*args, **kwargs)]
    return wrapped


def _to_float(value) -> Optional[float]:
    """Safely convert a value to float, returning None if not possible/blank."""
    if value is None:
        return None
    if isinstance(value, (int, float)):
        return float(value)
    value = str(value).strip().replace(",", "")
    if value == "" or value.lower() in ("na", "n/a", "none", "null"):
        return None
    try:
        return float(value)
    except ValueError:
        return None


def is_elevated(value, threshold) -> bool:
    """True if value >= threshold (High/Abnormal-high check)."""
    v = _to_float(value)
    t = _to_float(threshold)
    if v is None or t is None:
        return False
    return v >= t


def is_above(value, threshold) -> bool:
    """True if value > threshold (strict)."""
    v = _to_float(value)
    t = _to_float(threshold)
    if v is None or t is None:
        return False
    return v > t


def is_low(value, threshold) -> bool:
    """True if value <= threshold (Low check)."""
    v = _to_float(value)
    t = _to_float(threshold)
    if v is None or t is None:
        return False
    return v <= t


def is_below(value, threshold) -> bool:
    """True if value < threshold (strict low)."""
    v = _to_float(value)
    t = _to_float(threshold)
    if v is None or t is None:
        return False
    return v < t


def in_range(value, low, high) -> bool:
    """True if low <= value <= high."""
    v = _to_float(value)
    lo = _to_float(low)
    hi = _to_float(high)
    if v is None or lo is None or hi is None:
        return False
    return lo <= v <= hi


def is_male(patient: Dict[str, Any]) -> bool:
    sex = str(patient.get("sex", "")).strip().lower()
    return sex in ("m", "male")


def is_female(patient: Dict[str, Any]) -> bool:
    sex = str(patient.get("sex", "")).strip().lower()
    return sex in ("f", "female")


def get_age(patient: Dict[str, Any]) -> Optional[float]:
    return _to_float(patient.get("age"))

def get_bmi(patient: Dict[str, Any]) -> Optional[float]:
    return _to_float(patient.get("bmi"))

def get_waist(patient: Dict[str, Any]) -> Optional[float]:
    """Return waist circumference in cm, or None if unavailable."""
    waist_cm = _to_float(patient.get("waist_cm"))
    if waist_cm is not None:
        return waist_cm

    waist_in = _to_float(patient.get("waist_inch"))
    if waist_in is not None:
        return round(waist_in * 2.54, 1)

    return None
def get_teen_bmi_cutoff(patient: Dict[str, Any]) -> Optional[float]:
    """IAP overweight cut-off (23-equivalent curve) for the patient's age and sex."""
    age = get_age(patient)
    if age is None:
        return None
    if is_male(patient):
        table = THRESHOLDS.get("bmi_teen_boy", {})
    elif is_female(patient):
        table = THRESHOLDS.get("bmi_teen_girl", {})
    else:
        return None                      # sex unknown: can't pick a chart
    age_key = min(max(round(age * 2) / 2, 10.0), 18.0)
    return _to_float(table.get(f"{age_key:.1f}"))

# def fib4_score(age, ast, platelets, alt) -> Optional[float]:
#     """FIB-4 = (age * AST) / (platelets * sqrt(ALT))"""
#     age = _to_float(age)
#     ast = _to_float(ast)
#     platelets = _to_float(platelets)
#     alt = _to_float(alt)
#     if None in (age, ast, platelets, alt) or platelets == 0 or alt <= 0:
#         return None
#     try:
#         return (age * ast) / (platelets * math.sqrt(alt))
#     except (ValueError, ZeroDivisionError):
#         return None


def _fmt_values(**kwargs) -> str:
    parts = []
    for k, v in kwargs.items():
        if v is None or str(v).strip() == "":
            continue
        parts.append(f"{k} = {v}")
    return "; ".join(parts) if parts else "no data"

def _track(triggered_list: list, name: str, value: Any, threshold: Any, op: str, condition_met: bool):
    if condition_met:
        v = _to_float(value)
        if v is not None:
            triggered_list.append(f"{name}={v} ({op}{threshold})")


def _track_range(triggered_list: list, name: str, value: Any, low: Any, high: Any, condition_met: bool):
    if condition_met:
        v = _to_float(value)
        if v is not None:
            triggered_list.append(f"{name}={v} ({low}-{high})")
# ---------------------------------------------------------------------------
# 2. Thresholds — loaded from an external JSON file
# ---------------------------------------------------------------------------
#
# The JSON file must contain two top-level objects:
#   "THRESHOLDS"  -> threshold1, the "Significant Pattern" tier
#   "THRESHOLDS2" -> threshold2, the "Early Pattern" tier
#
# Any value that needs to be a (low, high) range pair (e.g.
# tsh_borderline_hypothyroid, free_t4_range) must be stored as a
# 2-element JSON array; it gets converted to a Python tuple on load so
# existing code that does THRESHOLDS2["key"][0] / [1] keeps working.
 
# fixed: this was `sys.argv[3] if len(sys.argv) > 3 else None`, which is None on any
# non-CLI import - THRESHOLDS/THRESHOLDS2 silently stayed {} for every evaluate_* call.
# Default to the real thresholds file next to this script, same pattern as
# blood_conditions_functions_AI.py's DEFAULT_THRESHOLDS_PATH; --thresholds/sys.argv[3]
# still overrides this when run as a CLI script.
DEFAULT_THRESHOLDS_PATH = os.path.join(SCRIPT_DIR, "Blood_metropolis_threshold.json")
 
 
def _tupleize_ranges(d: Dict[str, Any]) -> Dict[str, Any]:
    """Convert any 2-element list values into tuples (for range thresholds)."""
    out = {}
    for k, v in d.items():
        if isinstance(v, list) and len(v) == 2 and all(isinstance(x, (int, float)) for x in v):
            out[k] = tuple(v)
        else:
            out[k] = v
    return out
 
 
def _load_thresholds(path: str = DEFAULT_THRESHOLDS_PATH):
    """Load THRESHOLDS and THRESHOLDS2 dicts from a JSON file."""
    if path is None:
        raise FileNotFoundError(
            "No thresholds JSON path given. Pass one as the third CLI argument "
            "(python blood_conditions_functions_SDT.py <input> <output> <thresholds.json>)."
        )
    try:
        with open(path, "r", encoding="utf-8") as f:
            data = json.load(f)
    except FileNotFoundError:
        raise FileNotFoundError(
            f"Thresholds JSON file not found at '{path}'. "
            "Pass a valid path as the third CLI argument, or place a "
            "thresholds.json file next to this script."
        )
    except json.JSONDecodeError as e:
        raise ValueError(f"Thresholds JSON file at '{path}' is not valid JSON: {e}")
 
    if "THRESHOLDS" not in data or "THRESHOLDS2" not in data:
        raise ValueError(
            f"Thresholds JSON file at '{path}' must contain both "
            "'THRESHOLDS' and 'THRESHOLDS2' top-level keys."
        )
 
    thresholds1 = _tupleize_ranges(data["THRESHOLDS"])
    thresholds2 = _tupleize_ranges(data["THRESHOLDS2"])
    return thresholds1, thresholds2
 
 
# Module-level THRESHOLDS / THRESHOLDS2 populated at import time from the
# default JSON path so existing evaluator functions (which reference the
# module-level names directly) keep working unchanged. Call
# load_thresholds_from_file() to reload from a different path (e.g. when
# a custom path is given on the CLI).
THRESHOLDS: Dict[str, Any] = {}
THRESHOLDS2: Dict[str, Any] = {}
 
 
def load_thresholds_from_file(path: str = DEFAULT_THRESHOLDS_PATH) -> None:
    """(Re)load the module-level THRESHOLDS / THRESHOLDS2 dicts from JSON."""
    global THRESHOLDS, THRESHOLDS2
    t1, t2 = _load_thresholds(path)
    THRESHOLDS = t1
    THRESHOLDS2 = t2
 
 
# Load thresholds at import time using the default path, if present, so
# the module works out of the box. If it's missing, defer the error until
# process_csv()/main actually needs the values (so e.g. `import
# condition_evaluators` for its helper functions alone doesn't blow up).
try:
    load_thresholds_from_file()
except (FileNotFoundError, ValueError) as _e:
    print(f"[WARN] {_e}")
 


# ---------------------------------------------------------------------------
# 3. Evaluators — one per condition
# ---------------------------------------------------------------------------

def evaluate_type2_diabetes(labs, patient, symptoms, family_history, past_history):
    age = get_age(patient)
    bmi = get_bmi(patient)
    waist =  get_waist(patient)
     # 2. Pull values from labs / patient
    fpg = labs.get("fasting_glucose")
    hba1c = labs.get("hba1c")
    fasting_insulin = labs.get("fasting_insulin")
    postprandial = labs.get("Postprandial")
    ogtt = labs.get("ogtt")
    if  fpg is None or hba1c is None :
        return [{"Condition": "Type 2 Diabetes", "Category": INSUFFICIENT_DATA,"Values": "", "TriggeredValues": "", "PartialTriggered": ""}]
    
        # 3. Check if values are abnormal
    fpg_flag = is_elevated(fpg, THRESHOLDS["fasting_plasma_glucose_high"])
    hba1c_flag = is_elevated(hba1c, THRESHOLDS["hba1c_high"])
    bmi_adult_flag = is_elevated(bmi, THRESHOLDS["bmi_adult"])
    bmi_teen_flag  = is_elevated(bmi, get_teen_bmi_cutoff(patient))                                     # age/sex-specific table
    if is_male(patient):
        waist_flag = is_elevated(waist, THRESHOLDS["waist_men"])
    elif is_female(patient):
        waist_flag = is_elevated(waist, THRESHOLDS["waist_women"])
    else:
        waist_flag = False  

    fpg_borderline_flag = is_elevated(fpg, THRESHOLDS2["fasting_plasma_glucose_borderline_low"])
    hba1c_borderline_flag = is_elevated(hba1c, THRESHOLDS2["hba1c_borderline_low"])
    
    risk = bool(family_history or past_history)   # lists; empty = False

    # susceptible depends only on age/BMI/waist/risk - computed first so the
    # category decision below (which depends on it) and the age>=30 screening
    # branch further down (which depends on category) both have what they
    # need, in dependency order.
    susceptible = False
    if age is None:
        pass
    elif age <10:
        pass
    elif 10 <= age <= 17:
        susceptible = bmi_teen_flag and risk
    elif 18 <= age <= 29:
        susceptible = (bmi_adult_flag or waist_flag) and risk
    elif age >=30:
        susceptible = bmi_adult_flag

    # --- Decide category ---

    triggered, partial = [], []
    if (fpg_flag and hba1c_flag) or ((fpg_flag and hba1c_flag) and (symptoms or past_history or family_history)):
        category = "Significant Pattern"
        _track(triggered, "fasting_glucose", fpg, THRESHOLDS["fasting_plasma_glucose_high"], ">=", fpg_flag)
        _track(triggered, "hba1c", hba1c, THRESHOLDS["hba1c_high"], ">=", hba1c_flag)
    
    elif fpg_borderline_flag and hba1c_borderline_flag:
        category = "Early Pattern"
        _track(triggered, "fasting_glucose", fpg,
                     THRESHOLDS2["fasting_plasma_glucose_borderline_low"],">=", fpg_borderline_flag)
        _track(triggered, "hba1c", hba1c,
                     THRESHOLDS2["hba1c_borderline_low"],">=", hba1c_borderline_flag)

    elif susceptible or ((fpg_flag or hba1c_flag or fpg_borderline_flag or hba1c_borderline_flag) and risk):
        category = "Elevated susceptibility"
    else:
        category = "Typical"

    # --- Screening cadence ---
    if age is None:
        screening = "Age missing"
    elif age <10:
        screening = "No routine Screening"
    elif 10 <= age <= 17:
        screening = (
                    "Repeat every 3 months" if category == "Significant Pattern"
                    else "Repeat every 6 months or yearly" if category == "Early Pattern" or category == "Elevated susceptibility"
                    else ""
                )
    elif 18 <= age <= 29:
        screening = (
            "Repeat every 3 months" if category == "Significant Pattern"
            else "Repeat every 6 months or yearly" if category == "Early Pattern" or category == "Elevated susceptibility"
            else ""
        )
    elif age >=30:
        screening = (
                    "Repeat every 3 months" if category == "Significant Pattern"
                    else "Repeat every 6 months or yearly" if category == "Early Pattern" or category == "Elevated susceptibility"
                    else ""
                )
    else:
        screening = (
                    "Repeat every 3 months" if category == "Significant Pattern"
                    else "Repeat every 6 months or yearly" if category == "Early Pattern" or category == "Elevated susceptibility"
                    else ""
                )
    if is_female(patient) and patient.get("pregnant"):
        susceptible = True
        screening = "Screen at first antenatal visit and again at 24-28 weeks"
    elif is_female(patient) and patient.get("previous_gdm"):
        susceptible = True
        screening = "Continue every 1-3 years"

    # Anything abnormal that didn't make the full pattern goes in "partial"
    if category in ("Elevated susceptibility", "Typical"):
        if fpg_flag:
            _track(partial, "fasting_glucose", fpg, THRESHOLDS["fasting_plasma_glucose_high"], ">=", True)
        elif fpg_borderline_flag:
            _track(partial, "fasting_glucose", fpg,
                     THRESHOLDS2["fasting_plasma_glucose_borderline_low"], ">=", fpg_borderline_flag)
        if hba1c_flag:
            _track(partial, "hba1c", hba1c, THRESHOLDS["hba1c_high"], ">=", True)
        elif hba1c_borderline_flag:
            _track(partial, "hba1c", hba1c,
                                             THRESHOLDS2["hba1c_borderline_low"], ">=", True)


 # --- Missing confirmatory tests ---
    a1c_abnormal = hba1c_flag or hba1c_borderline_flag
    fpg_abnormal = fpg_flag or fpg_borderline_flag
    # insulin_abnormal = insulin_flag or insulin_borderline_flag

    missing_tests = []
    if fpg is None:
        missing_tests.append("Fasting glucose")
    if hba1c is None:
        missing_tests.append("HbA1c")
    if fasting_insulin is None:
        missing_tests.append("Fasting insulin")
    if ogtt is None or postprandial is None :                      # two_h = ogtt, or postprandial if ogtt is missing
        missing_tests.append("2-hour OGTT or postprandial glucose")

    if (a1c_abnormal or fpg_abnormal) and missing_tests:
        abnormal = []
        if hba1c_flag:
            _track(abnormal, "hba1c", hba1c, THRESHOLDS["hba1c_high"], ">=", True)
        elif hba1c_borderline_flag:
            _track(abnormal, "hba1c", hba1c, THRESHOLDS2["hba1c_borderline_low"], ">=", True)
        if fpg_flag:
            _track(abnormal, "fasting_glucose", fpg, THRESHOLDS["fasting_plasma_glucose_high"], ">", True)
        elif fpg_borderline_flag:
            _track(abnormal, "fasting_glucose", fpg, THRESHOLDS2["fasting_plasma_glucose_borderline_low"], ">", True)
    recommendation = screening
    if (a1c_abnormal or fpg_abnormal) and missing_tests:
        recommendation = ("Abnormal " + ", ".join(abnormal)
                       + " found. Please complete: " + "; ".join(missing_tests)
                       + ". These are required for excluding other causes. " + screening)

    return [{
        "Condition": "Type 2 Diabetes",
        "Category": category,
        "Values": _fmt_values(fasting_glucose=fpg, hba1c=hba1c,
                               bmi=bmi, waist_cm=waist),
        "TriggeredValues": ", ".join(triggered),
        "PartialTriggered": ", ".join(partial),
        "Screening": screening,
        "Recommendation": recommendation,
        }]
    
evaluate_type2_diabetes_schema = {
    'type': 'function',
    'function': {
        'name': 'evaluate_type2_diabetes',
        'description': ('Evaluate Type 2 Diabetes / prediabetes from fasting glucose, HbA1c, and fasting insulin. '
                        'Blood-only - no genetics dependency.'),
        'parameters': {
            'type': 'object',
            'properties': {
                'fasting_glucose': {'type': ['number', 'null'], 'description': 'Fasting plasma glucose, mg/dL. Null if not tested.'},
                'hba1c': {'type': ['number', 'null'], 'description': 'HbA1c, %. Null if not tested.'},
                'fasting_insulin': {'type': ['number', 'null'], 'description': 'Fasting insulin, uIU/mL. Null if not tested.'},
                'ogtt': {'type': ['number', 'null'], 'description': '2-hour plasma glucose after 75 g OGTT, mg/dL. Null if not tested.'},
                'postprandial': {'type': ['number', 'null'], 'description': 'Postprandial glucose, mg/dL. Used only if ogtt is null.'},
                'bmi': {'type': ['number', 'null'], 'description': 'Body Mass Index, kg/m². Null if not tested.'},
                'waist': {'type': ['number', 'null'], 'description': 'Waist circumference, cm. Null if not tested.'},
                'family_history': {'type': 'array', 'items': {'type': 'string',
                    'enum': USER_CONTEXT.get('Type 2 Diabetes', {}).get('family_history', [])},
                    'description': 'Which of these the patient reports in family history.'},
                'past_history': {'type': 'array', 'items': {'type': 'string',
                    'enum': USER_CONTEXT.get('Type 2 Diabetes', {}).get('past_history', [])},
                    'description': "Which of these are in the patient's own past medical history."},
                'symptoms': {'type': 'array', 'items': {'type': 'string',
                    'enum': USER_CONTEXT.get('Type 2 Diabetes', {}).get('symptoms', [])},
                    'description': 'Which of these symptoms the patient reports.'},
            },
            'required': ['fasting_glucose', 'hba1c', 'bmi', 'waist', 'family_history', 'past_history', 'symptoms'],
            'additionalProperties': False,
        },
        'strict': True,
    },
}

def evaluate_maturity_onset_diabetes_of_the_young(labs, patient, symptoms, family_history, past_history):
    # 2. Pull values from labs / patient
    fpg = labs.get("fasting_glucose")
    hba1c = labs.get("hba1c")
    age = get_age(patient)

    if age is None or fpg is None or hba1c is None:
        return [{"Condition": "Maturity-Onset Diabetes of the Young", "Category": INSUFFICIENT_DATA, "Values": "", "TriggeredValues": "", "PartialTriggered": ""}]

    # 3. Check if values are abnormal
    fpg_flag = is_elevated(fpg, THRESHOLDS["fasting_plasma_glucose_high"])
    hba1c_flag = is_elevated(hba1c, THRESHOLDS["hba1c_high"])
    age_flag = is_below(age, THRESHOLDS["age_low"])

    fpg_borderline_flag = is_elevated(fpg, THRESHOLDS2["fasting_plasma_glucose_borderline_high_MODY"])
    hba1c_borderline_flag = is_elevated(hba1c, THRESHOLDS2["hba1c_borderline_MODY"])
    # 4. Decide category
    # Note: definitive diagnosis requires genetic testing; this is a lab-pattern flag only.
    triggered = []
    partial_triggered = []
    if age_flag and fpg_flag and hba1c_flag and family_history:
        category = "Significant Pattern"
        _track(triggered, "age", age, THRESHOLDS["age_low"], "<", age_flag)
        _track(triggered, "fasting_glucose", fpg, THRESHOLDS["fasting_plasma_glucose_high"], ">=", fpg_flag)
        _track(triggered, "hba1c", hba1c, THRESHOLDS["hba1c_high"], ">=", hba1c_flag)
        
    elif age_flag and fpg_borderline_flag and hba1c_borderline_flag and family_history:
            category = "Early Pattern"
            _track(triggered, "age", age, THRESHOLDS["age_low"], "<", age_flag)
            _track(triggered, "fasting_glucose", fpg, THRESHOLDS2["fasting_plasma_glucose_borderline_high_MODY"], ">=", fpg_borderline_flag)
            _track(triggered, "hba1c", hba1c, THRESHOLDS2["hba1c_borderline_MODY"], ">=", hba1c_borderline_flag)
    elif (age_flag and ((fpg_flag and hba1c_flag) or (fpg_borderline_flag and hba1c_borderline_flag))) or (age_flag and ((fpg_flag and hba1c_flag) or (fpg_borderline_flag and hba1c_borderline_flag))  and (symptoms or past_history)):
        category = "Elevated susceptibility"
        if age_flag:
                if fpg_flag:
                    _track(partial_triggered, "fasting_glucose", fpg, THRESHOLDS["fasting_plasma_glucose_high"], ">=", fpg_flag)
                elif fpg_borderline_flag:
                    _track(partial_triggered, "fasting_glucose", fpg, THRESHOLDS2["fasting_plasma_glucose_borderline_high_MODY"], ">=", fpg_borderline_flag)
                if hba1c_flag:
                    _track(partial_triggered, "hba1c", hba1c, THRESHOLDS["hba1c_high"], ">=", hba1c_flag)
                elif hba1c_borderline_flag:
                    _track(partial_triggered, "hba1c", hba1c, THRESHOLDS2["hba1c_borderline_MODY"], ">=", hba1c_borderline_flag)
            
    else:
        category = "Typical"
        if age_flag:
            if fpg_flag:
                _track(partial_triggered, "fasting_glucose", fpg, THRESHOLDS["fasting_plasma_glucose_high"], ">=", fpg_flag)
            elif fpg_borderline_flag:
                _track(partial_triggered, "fasting_glucose", fpg, THRESHOLDS2["fasting_plasma_glucose_borderline_high_MODY"], ">=", fpg_borderline_flag)
            if hba1c_flag:
                _track(partial_triggered, "hba1c", hba1c, THRESHOLDS["hba1c_high"], ">=", hba1c_flag)
            elif hba1c_borderline_flag:
                _track(partial_triggered, "hba1c", hba1c, THRESHOLDS2["hba1c_borderline_MODY"], ">=", hba1c_borderline_flag)
    
    # --- Screening cadence ---
    if age is None:
        screening = "Age missing"
    elif age < 0.5:
        screening = ("Diabetes diagnosed before 6 months of age: refer for genetic testing for "
                     "neonatal diabetes - do not wait for "
                     "islet autoantibody results.")
    elif age < 26:
        screening = (
                    "Consider genetic testing" if category == "Significant Pattern" or category == "Early Pattern"
                    else "Perform tests for islet autoantibodies and C-peptide; if they're negative and C-peptide is preserved, then consider genetic testing" if category == "Elevated susceptibility"
                    else ""
                )
    elif age <= 35:
        screening = (
            "Perform tests for islet autoantibodies and C-peptide; if they're negative and C-peptide is preserved, then consider genetic testing" if category == "Significant Pattern" or  category == "Early Pattern" or category == "Elevated susceptibility"
            else ""
        )
    else:
        screening = ""
     # --- Missing confirmatory tests ---
    
    a1c_abnormal = hba1c_flag or hba1c_borderline_flag
    fpg_abnormal = fpg_flag or fpg_borderline_flag

    missing_tests = []
    if fpg is None:
        missing_tests.append("Fasting glucose")
    if hba1c is None:
        missing_tests.append("HbA1c")
    

    recommendation = screening
    if (a1c_abnormal or fpg_abnormal) and age_flag and missing_tests:
        abnormal = []
        if hba1c_flag:
            _track(abnormal, "hba1c", hba1c, THRESHOLDS["hba1c_high"], ">=", True)
        elif hba1c_borderline_flag:
            _track(abnormal, "hba1c", hba1c, THRESHOLDS2["hba1c_borderline_MODY"], ">=", True)
        if fpg_flag:
            _track(abnormal, "fasting_glucose", fpg, THRESHOLDS["fasting_plasma_glucose_high"], ">", True)
        elif fpg_borderline_flag:
            _track(abnormal, "fasting_glucose", fpg, THRESHOLDS2["fasting_plasma_glucose_borderline_high_MODY"], ">=", True)
        recommendation = ("Abnormal " + ", ".join(abnormal)
                               + " found. Please complete: " + "; ".join(missing_tests) + "; Islet autoantibodies: GAD65, IA-2, ZnT8 ; C-peptide: fasting or random (paired with glucose) and Fasting insulin. "
                               + ". These are required for excluding other causes. " + screening)

    return [{
        "Condition": "Maturity-Onset Diabetes of the Young",
        "Category": category,
        "Values": _fmt_values(fasting_glucose=fpg, hba1c=hba1c, age=age),
        "TriggeredValues": ", ".join(triggered),
        "PartialTriggered": ", ".join(partial_triggered),
        "Screening": screening,
        "Recommendation": recommendation,
    }]
evaluate_maturity_onset_diabetes_of_the_young_schema = {
    'type': 'function',
    'function': {
        'name': 'evaluate_maturity_onset_diabetes_of_the_young',
        'description': 'Evaluate Maturity-Onset Diabetes of the Young (MODY) susceptibility from fasting glucose and hba1c. Age is a direct trigger (early-onset threshold), not just report metadata. Blood-only - no genetics dependency.',
        'parameters': {
            'type': 'object',
            'properties': {
                'fasting_glucose': {
                    'type': ['number', 'null'],
                    'description': 'fasting_glucose, mg/dL. Null if not tested.',
                },
                'hba1c': {
                    'type': ['number', 'null'],
                    'description': 'hba1c, %. Null if not tested.',
                },
                'age': {
                    'type': 'integer',
                    'description': "Patient's age in years.",
                },
                'bmi': {
                    'type': ['number', 'null'], 
                    'description': 'Body Mass Index, kg/m². Null if not tested.'
                },
                'family_history': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Maturity-Onset Diabetes of the Young', {}).get('family_history', []),
                    },
                    'description': 'Which of these the patient reports in family history.',
                },
                'past_history': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Maturity-Onset Diabetes of the Young', {}).get('past_history', []),
                    },
                    'description': "Which of these are in the patient's own past medical history.",
                },
                'symptoms': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Maturity-Onset Diabetes of the Young', {}).get('symptoms', []),
                    },
                    'description': 'Which of these symptoms the patient reports.',
                },
            },
            'required': ['fasting_glucose', 'hba1c', 'age', 'bmi','family_history', 'past_history', 'symptoms'],
            'additionalProperties': False,
        },
        'strict': True,
    },
}

def evaluate_hypothyroidism(labs, patient, symptoms, family_history, past_history):
    # 2. Pull values from labs / patient
    tsh = labs.get("tsh")
    free_t4 = labs.get("free_t4")
    total_t4 = labs.get("total_t4")
    tpoab = labs.get("tpoab")

    if tsh is None or (free_t4 is None and total_t4 is None):
        return [{"Condition": "Hypothyroidism", "Category": INSUFFICIENT_DATA, "Values": "", "TriggeredValues": "", "PartialTriggered": ""}]

    # 3. Check if values are abnormal
    tsh_flag = is_above(tsh, THRESHOLDS["tsh_high_hypothyroid"])
    t4_flag = is_below(free_t4, THRESHOLDS["free_t4_low_hypothyroid"])
    t4_total_flag= is_below(total_t4, THRESHOLDS["total_t4_low_hypothyroid"])
    tpoab_flag = is_elevated(tpoab,THRESHOLDS["TPOAB_UPPER_NORMAL"])
    tsh_borderline_flag = in_range(
        tsh, THRESHOLDS2["tsh_borderline_hypothyroid"][0],
        THRESHOLDS2["tsh_borderline_hypothyroid"][1]
    )
    t4_normal_flag = in_range(
        free_t4, THRESHOLDS2["free_t4_range"][0],
        THRESHOLDS2["free_t4_range"][1]
    )
    total_t4_normal_flag = in_range(
            total_t4, THRESHOLDS2["total_t4_range"][0],
            THRESHOLDS2["total_t4_range"][1]
        )

    # 4. Decide category
    triggered = []
    partial_triggered = []
    has_context = symptoms or family_history or past_history
    t4_any = t4_flag or t4_total_flag
    T4_normal_any = t4_normal_flag or total_t4_normal_flag
    

    if (
        (tsh_flag and t4_any and tpoab_flag)
        or (tsh_flag and t4_any and tpoab_flag and has_context)
    ):
        category = "Significant Pattern"
        _track(triggered, "tsh", tsh, THRESHOLDS["tsh_high_hypothyroid"], ">=", tsh_flag)
        _track(triggered, "free_t4", free_t4, THRESHOLDS["free_t4_low_hypothyroid"], "<", t4_flag)
        _track(triggered, "total_t4", total_t4, THRESHOLDS["total_t4_low_hypothyroid"], "<", t4_total_flag)
        _track(triggered, "tpoab", tpoab, THRESHOLDS["TPOAB_UPPER_NORMAL"], ">=", tpoab_flag)
    elif(
        (tsh_flag and t4_any)
        or (tsh_flag and t4_any and has_context)
        or (tsh_borderline_flag and T4_normal_any and tpoab_flag)
        or (tsh_borderline_flag and T4_normal_any and tpoab_flag and has_context)
    ):
        category = "Early Pattern"
        _track_range(triggered, "tsh", tsh, THRESHOLDS2["tsh_borderline_hypothyroid"][0], THRESHOLDS2["tsh_borderline_hypothyroid"][1], tsh_borderline_flag)
        _track_range(triggered, "free_t4", free_t4, THRESHOLDS2["free_t4_range"][0], THRESHOLDS2["free_t4_range"][1], t4_normal_flag)
        _track_range(triggered, "total_t4", total_t4, THRESHOLDS2["total_t4_range"][0], THRESHOLDS2["total_t4_range"][1], total_t4_normal_flag)
        _track(triggered, "tpoab", tpoab, THRESHOLDS["TPOAB_UPPER_NORMAL"], ">=", tpoab_flag)
    elif tsh_borderline_flag and T4_normal_any:
            category = "Elevated susceptibility"
            _track_range(triggered, "tsh", tsh, THRESHOLDS2["tsh_borderline_hypothyroid"][0], THRESHOLDS2["tsh_borderline_hypothyroid"][1], tsh_borderline_flag)
            _track_range(triggered, "free_t4", free_t4, THRESHOLDS2["free_t4_range"][0], THRESHOLDS2["free_t4_range"][1], t4_normal_flag)
            _track_range(triggered, "total_t4", total_t4, THRESHOLDS2["total_t4_range"][0], THRESHOLDS2["total_t4_range"][1], total_t4_normal_flag)
            _track(triggered, "tpoab", tpoab, THRESHOLDS["TPOAB_UPPER_NORMAL"], ">=", tpoab_flag)
    else:
        category = "Typical"
        if tsh_flag:
            _track(partial_triggered, "tsh", tsh, THRESHOLDS["tsh_high_hypothyroid"], ">=", tsh_flag)
        elif tsh_borderline_flag:
            _track_range(partial_triggered, "tsh", tsh, THRESHOLDS2["tsh_borderline_hypothyroid"][0], THRESHOLDS2["tsh_borderline_hypothyroid"][1], tsh_borderline_flag)
        if t4_flag:
            _track(partial_triggered, "free_t4", free_t4, THRESHOLDS["free_t4_low_hypothyroid"], "<", t4_flag)
        # elif t4_normal_flag:
        #     _track_range(partial_triggered, "free_t4", free_t4, THRESHOLDS2["free_t4_range"][0], THRESHOLDS2["free_t4_range"][1], t4_normal_flag)
        _track(partial_triggered, "tpoab", tpoab, THRESHOLDS["TPOAB_UPPER_NORMAL"], ">=", tpoab_flag) 
        
    
    screening = "see a GP soon and repeat TSH and free T4" if category in ("Significant Pattern", "Early Pattern") else "repeat TSH and free T4 in 6-12 months" if category == "Elevated susceptibility" else ""
    
    tsh_abnormal = tsh_flag or tsh_borderline_flag
    t4_abnormal = t4_flag or t4_total_flag
    TPOAB_abnormal = tpoab_flag
    missing_tests = []
    if tsh is None:
        missing_tests.append("TSH")
    if free_t4 is None:
        missing_tests.append("Free T4")
    if tpoab is None:
        missing_tests.append("TPOAb")
        
    recommendation = screening
    abnormal_names = [
        name for name, flag in (
            ("TSH", tsh_abnormal),
            ("Free T4", t4_abnormal),
            ("TPOAb", TPOAB_abnormal),
        ) if flag
    ]

    if abnormal_names and missing_tests:
        recommendation = (
            f"Abnormal {', '.join(abnormal_names)} found. "
            f"Please complete: {'; '.join(missing_tests)}. "
            f"These are required for excluding other causes. {screening}"
        )
    elif abnormal_names and category != "Typical":
        recommendation = (
            f"Abnormal {', '.join(abnormal_names)} found. "
            f"All required tests are available. {screening}"
        )
        

    return [{
        "Condition": "Hypothyroidism",
        "Category": category,
        "Values": _fmt_values(tsh=tsh, free_t4=free_t4, tpoab=tpoab),
        "TriggeredValues": ", ".join(triggered),
        "PartialTriggered": ", ".join(partial_triggered),
        "Screening": screening,
        "Recommendation": recommendation,
    }]
evaluate_hypothyroidism_schema = {
    'type': 'function',
    'function': {
        'name': 'evaluate_hypothyroidism',
        'description': 'Evaluate Hypothyroidism susceptibility from tsh, free_t4 and tpoab. Blood-only - no genetics dependency.',
        'parameters': {
            'type': 'object',
            'properties': {
                'tsh': {
                    'type': ['number', 'null'],
                    'description': 'tsh, uIU/L. Null if not tested.',
                },
                'free_t4': {
                    'type': ['number', 'null'],
                    'description': 'free_t4, ng/dL. Null if not tested.',
                },
                'tpoab': {
                    'type': ['number', 'null'],
                    'description': 'tpoab, IU/mL. Null if not tested.',
                },
                'total_t4': {
                    'type': ['number', 'null'],
                    'description': 'total_t4, ug/dL. Null if not tested.',
                },
                'family_history': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Hypothyroidism', {}).get('family_history', []),
                    },
                    'description': 'Which of these the patient reports in family history.',
                },
                'past_history': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Hypothyroidism', {}).get('past_history', []),
                    },
                    'description': "Which of these are in the patient's own past medical history.",
                },
                'symptoms': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Hypothyroidism', {}).get('symptoms', []),
                    },
                    'description': 'Which of these symptoms the patient reports.',
                },
            },
            'required': ['tsh', 'free_t4', 'tpoab', 'family_history', 'past_history', 'symptoms'],
            'additionalProperties': False,
        },
        'strict': True,
    },
}

def evaluate_hyperthyroidism(labs, patient, symptoms, family_history, past_history):
    # 2. Pull values from labs / patient
    tsh = labs.get("tsh")
    free_t4 = labs.get("free_t4")
    free_t3 = labs.get("free_t3")
    tpoab = labs.get("tpoab")
    total_t4 = labs.get("total_t4")
    total_t3 = labs.get("total_t3")

    if tsh is None or (free_t4 is None and total_t4 is None) or (free_t3 is None and total_t3 is None):
        return [{"Condition": "Hyperthyroidism", "Category": INSUFFICIENT_DATA, "Values": "", "TriggeredValues": "", "PartialTriggered": ""}]

    # 3. Check if values are abnormal
    tpoab_flag = is_elevated(tpoab,THRESHOLDS["TPOAB_UPPER_NORMAL"])
    tsh_flag = is_below(tsh, THRESHOLDS["tsh_low_hyperthyroid"])
    t4_flag = is_above(free_t4, THRESHOLDS["free_t4_high_hyperthyroid"])
    t3_flag = is_above(free_t3, THRESHOLDS["free_t3_high_hyperthyroid"])
    total_t3_flag = is_above(total_t3, THRESHOLDS["total_t3_high_hyperthyroid"])
    total_t4_flag = is_above(total_t4, THRESHOLDS["total_t4_high_hyperthyroid"])

    tsh_borderline_flag = in_range(
        tsh, THRESHOLDS2["tsh_borderline_hyperthyroid"][0],
        THRESHOLDS2["tsh_borderline_hyperthyroid"][1]
    )
    t4_normal_flag = in_range(
        free_t4, THRESHOLDS2["free_t4_range"][0],
        THRESHOLDS2["free_t4_range"][1]
    )
    t3_normal_flag = in_range(
        free_t3, THRESHOLDS2["free_t3_range"][0],
        THRESHOLDS2["free_t3_range"][1]
    )
    total_t4_normal_flag = in_range(
        total_t4, THRESHOLDS2["total_t4_range"][0],
        THRESHOLDS2["total_t4_range"][1]
    )
    total_t3_normal_flag = in_range(
        total_t3, THRESHOLDS2["total_t3_range"][0],
        THRESHOLDS2["total_t3_range"][1]
    )

    t4_any = t4_flag or total_t4_flag
    t3_any = t3_flag or total_t3_flag
    T4_normal_any = t4_normal_flag or total_t4_normal_flag
    T3_normal_any = t3_normal_flag or total_t3_normal_flag
    has_context = symptoms or family_history or past_history
    # 4. Decide category
    triggered = []
    partial_triggered = []
    if (
        (tsh_flag and t4_any and t3_any and tpoab_flag) 
        or (tsh_flag and t4_any and t3_any and tpoab_flag and has_context)
    ):
        category = "Significant Pattern"
        _track(triggered, "tsh", tsh, THRESHOLDS["tsh_low_hyperthyroid"], "<", tsh_flag)
        _track(triggered, "free_t4", free_t4, THRESHOLDS["free_t4_high_hyperthyroid"], ">", t4_flag)
        _track(triggered, "free_t3", free_t3, THRESHOLDS["free_t3_high_hyperthyroid"], ">", t3_flag)
        _track(triggered, "tpoab", tpoab, THRESHOLDS["TPOAB_UPPER_NORMAL"], ">=", tpoab_flag)    
    elif(
        (tsh_flag and t4_any and t3_any)
        or (tsh_flag and t4_any and t3_any and has_context)
        or ( tsh_borderline_flag and T4_normal_any and T3_normal_any and tpoab_flag)
        or (tsh_borderline_flag and T4_normal_any and T3_normal_any and tpoab_flag and has_context)
    ):
        category = "Early Pattern"  
        _track_range(triggered, "tsh", tsh, THRESHOLDS2["tsh_borderline_hyperthyroid"][0], THRESHOLDS2["tsh_borderline_hyperthyroid"][1], tsh_borderline_flag)
        _track_range(triggered, "free_t4", free_t4, THRESHOLDS2["free_t4_range"][0], THRESHOLDS2["free_t4_range"][1], T4_normal_any)
        _track_range(triggered, "free_t3", free_t3, THRESHOLDS2["free_t3_range"][0], THRESHOLDS2["free_t3_range"][1], T3_normal_any)
        _track(triggered, "tpoab", tpoab, THRESHOLDS["TPOAB_UPPER_NORMAL"], ">=", tpoab_flag)   
    elif (
        (tsh_borderline_flag and T4_normal_any and T3_normal_any)
        or (tsh_borderline_flag and T4_normal_any and T3_normal_any and has_context)
    ):
        category = "Elevated susceptibility"  
        _track_range(triggered, "tsh", tsh, THRESHOLDS2["tsh_borderline_hyperthyroid"][0], THRESHOLDS2["tsh_borderline_hyperthyroid"][1], tsh_borderline_flag)
        _track_range(triggered, "free_t4", free_t4, THRESHOLDS2["free_t4_range"][0], THRESHOLDS2["free_t4_range"][1], T4_normal_any)
        _track_range(triggered, "free_t3", free_t3, THRESHOLDS2["free_t3_range"][0], THRESHOLDS2["free_t3_range"][1], T3_normal_any)
        _track(triggered, "tpoab", tpoab, THRESHOLDS["TPOAB_UPPER_NORMAL"], ">=", tpoab_flag) 
    else:
        category = "Typical"
        if tsh_flag:
            _track(partial_triggered, "tsh", tsh, THRESHOLDS["tsh_low_hyperthyroid"], "<", tsh_flag)
        elif tsh_borderline_flag:
            _track_range(partial_triggered, "tsh", tsh, THRESHOLDS2["tsh_borderline_hyperthyroid"][0], THRESHOLDS2["tsh_borderline_hyperthyroid"][1], tsh_borderline_flag)
        if t4_flag:
            _track(partial_triggered, "free_t4", free_t4, THRESHOLDS["free_t4_high_hyperthyroid"], ">", t4_flag)
        # elif t4_normal_flag:
        #     _track_range(partial_triggered, "free_t4", free_t4, THRESHOLDS2["free_t4_range"][0], THRESHOLDS2["free_t4_range"][1], t4_normal_flag)
        if t3_flag:
            _track(partial_triggered, "free_t3", free_t3, THRESHOLDS["free_t3_high_hyperthyroid"], ">", t3_flag)
        # elif t3_normal_flag:
        #     _track_range(partial_triggered, "free_t3", free_t3, THRESHOLDS2["free_t3_range"][0], THRESHOLDS2["free_t3_range"][1], t3_normal_flag)
        _track(partial_triggered, "tpoab", tpoab, THRESHOLDS["TPOAB_UPPER_NORMAL"], ">=", tpoab_flag)
    
    screening = "see a GP soon and repeat TSH and free T4" if category in ("Significant Pattern", "Early Pattern") else "repeat TSH and free T4 in 6-12 months" if category == "Elevated susceptibility" else ""
        
    tsh_abnormal = tsh_flag or tsh_borderline_flag
    t4_abnormal = t4_any
    t3_abnormal = t3_any
    TPOAB_abnormal = tpoab_flag
    missing_tests = []
    if tsh is None:
        missing_tests.append("TSH")
    if free_t4 is None:
        missing_tests.append("Free T4")
    if free_t3 is None:
        missing_tests.append("Free T3")
    if tpoab is None:
        missing_tests.append("TPOAb")
        
    recommendation = screening
    abnormal_names = [
        name for name, flag in (
            ("TSH", tsh_abnormal),
            ("Free T4", t4_abnormal),
            ("Free T3", t3_abnormal),
            ("TPOAb", TPOAB_abnormal),
        ) if flag
    ]

    if abnormal_names and missing_tests:
        recommendation = (
            f"Abnormal {', '.join(abnormal_names)} found. "
            f"Please complete: {'; '.join(missing_tests)} ; TRAb. "
            f"These are required for excluding other causes. {screening}"
        )
    elif abnormal_names and category != "Typical":
        recommendation = (
            f"Abnormal {', '.join(abnormal_names)} found. "
            f"All required tests are available. {screening}"
        )
          
    return [{
        "Condition": "Hyperthyroidism",
        "Category": category,
        "Values": _fmt_values(tsh=tsh, free_t4=free_t4, free_t3=free_t3, tpoab=tpoab),
        "TriggeredValues": ", ".join(triggered),
        "PartialTriggered": ", ".join(partial_triggered),
        "Screening": screening,
        "Recommendation": recommendation,
    }]
evaluate_hyperthyroidism_schema = {
    'type': 'function',
    'function': {
        'name': 'evaluate_hyperthyroidism',
        'description': 'Evaluate Hyperthyroidism susceptibility from tsh, free_t4, free_t3 and tpoab. Blood-only - no genetics dependency.',
        'parameters': {
            'type': 'object',
            'properties': {
                'tsh': {
                    'type': ['number', 'null'],
                    'description': 'tsh, uIU/mL. Null if not tested.',
                },
                'free_t4': {
                    'type': ['number', 'null'],
                    'description': 'free_t4, ng/dL. Null if not tested.',
                },
                'free_t3': {
                    'type': ['number', 'null'],
                    'description': 'free_t3, pg/mL. Null if not tested.',
                },
                'tpoab': {
                    'type': ['number', 'null'],
                    'description': 'tpoab, IU/mL. Null if not tested.',
                },
                'total_t4': {
                    'type': ['number', 'null'],
                    'description': 'total_t4, ug/dL. Null if not tested.',
                },
                'total_t3': {
                    'type': ['number', 'null'],
                    'description': 'total_t3, ng/dL. Null if not tested.',
                },
                'family_history': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Hyperthyroidism', {}).get('family_history', []),
                    },
                    'description': 'Which of these the patient reports in family history.',
                },
                'past_history': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Hyperthyroidism', {}).get('past_history', []),
                    },
                    'description': "Which of these are in the patient's own past medical history.",
                },
                'symptoms': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Hyperthyroidism', {}).get('symptoms', []),
                    },
                    'description': 'Which of these symptoms the patient reports.',
                },
            },
            'required': ['tsh', 'free_t4', 'free_t3', 'tpoab', 'family_history', 'past_history', 'symptoms'],
            'additionalProperties': False,
        },
        'strict': True,
    },
}

def evaluate_coronary_artery_disease(labs, patient, symptoms, family_history, past_history):
    # 2. Pull values from labs / patient
    ldl_c = labs.get("ldl_c")
    crp = labs.get("crp")
    lpa = labs.get("lpa")
    # hba1c = labs.get("hba1c")

    if (ldl_c is None or crp is None) and lpa is None:
        return [{"Condition": "Coronary Artery Disease", "Category": INSUFFICIENT_DATA, "Values": "", "TriggeredValues": "", "PartialTriggered": ""}]

    # 3. Check if values are abnormal
    ldl_flag = is_elevated(ldl_c, THRESHOLDS["ldl_high"])
    crp_flag = in_range(crp, THRESHOLDS["crp_high_cardiac"][0],THRESHOLDS["crp_high_cardiac"][1])
    crp_too_high = is_above(crp, THRESHOLDS["crp_high_cardiac"][1])
    lpa_borderline_flag = is_elevated(lpa, THRESHOLDS2["lpa_borderline_high"])

    # 4. Decide category
    triggered = []
    partial_triggered = []
    if ldl_flag and crp_flag or (ldl_flag and crp_flag and (symptoms or family_history or past_history)):
        category = "Significant Pattern"
        _track(triggered, "ldl_c", ldl_c, THRESHOLDS["ldl_high"], ">=", ldl_flag)
        _track_range(triggered, "crp", crp, THRESHOLDS["crp_high_cardiac"][0], THRESHOLDS["crp_high_cardiac"][1], crp_flag)
        _track(triggered, "crp", crp, THRESHOLDS["crp_high_cardiac"][1], ">", crp_too_high)
        _track(triggered, "lpa", lpa, THRESHOLDS2["lpa_borderline_high"], ">=", lpa_borderline_flag)
    elif lpa_borderline_flag or (ldl_flag or crp_flag):
        category = "Elevated susceptibility"
        _track(triggered, "lpa", lpa, THRESHOLDS2["lpa_borderline_high"], ">=", lpa_borderline_flag)
        _track(triggered, "ldl_c", ldl_c, THRESHOLDS["ldl_high"], ">=", ldl_flag)
        _track_range(triggered, "crp", crp, THRESHOLDS["crp_high_cardiac"][0], THRESHOLDS["crp_high_cardiac"][1], crp_flag)
        _track(triggered, "crp", crp, THRESHOLDS["crp_high_cardiac"][1], ">", crp_too_high)
    else:
        category = "Typical"
        _track(partial_triggered, "ldl_c", ldl_c, THRESHOLDS["ldl_high"], ">=", ldl_flag)
        _track_range(partial_triggered, "crp", crp, THRESHOLDS["crp_high_cardiac"][0], THRESHOLDS["crp_high_cardiac"][1], crp_flag)
        _track(partial_triggered, "crp", crp, THRESHOLDS["crp_high_cardiac"][1], ">", crp_too_high)
        _track(partial_triggered, "lpa", lpa, THRESHOLDS2["lpa_borderline_high"], ">=", lpa_borderline_flag)

    # --- Screening cadence --- Lp(a) is normally a one-time test (doesn't fluctuate like
    # LDL/CRP), so when it's the only thing driving "Elevated susceptibility" the retest
    # cadence shouldn't apply to it.
    lpa_only = lpa_borderline_flag and not (ldl_flag or crp_flag) and not crp_too_high
    screening = (
        "Discuss with a cardiologist or GP promptly; repeat lipid panel and hsCRP in 6-12 weeks" if category == "Significant Pattern"
        else ("Lipoprotein(a) is typically measured once and does not need to be repeated" if lpa_only
              else "Repeat lipid panel and hsCRP in 6-12 months") if category == "Elevated susceptibility"
        else ""
    )
    if crp_too_high:
        screening += (" hs-CRP above 10 mg/L  is clinically significant because it usually reflects an active inflammatory process rather than cardiovascular risk"
                       "; repeating the test in 2-4 weeks.")

    ldl_abnormal = ldl_flag
    crp_abnormal = crp_flag
    lpa_abnormal = lpa_borderline_flag
    missing_tests = []
    if ldl_c is None:
        missing_tests.append("LDL Cholesterol")
    if crp is None:
        missing_tests.append("CRP")
    if lpa is None:
        missing_tests.append("Lipoprotein(a)")

    recommendation = screening
    abnormal_names = [
        n for n, f in (
            ("LDL Cholesterol", ldl_abnormal),
            ("CRP", crp_abnormal),
            ("Lipoprotein(a)", lpa_abnormal),
        ) if f
    ]
    if abnormal_names and missing_tests:
        recommendation = (
            f"Abnormal {', '.join(abnormal_names)} found. "
            f"Please complete: {'; '.join(missing_tests)}. "
            f"These are required for excluding other causes. {screening}"
        )
    elif abnormal_names and category != "Typical":
        recommendation = (
            f"Abnormal {', '.join(abnormal_names)} found. "
            f"All required tests are available. {screening}"
        )

    return [{
        "Condition": "Coronary Artery Disease",
        "Category": category,
        "Values": _fmt_values(ldl_c=ldl_c, crp=crp, lpa=lpa),
        "TriggeredValues": ", ".join(triggered),
        "PartialTriggered": ", ".join(partial_triggered),
        "Screening": screening,
        "Recommendation": recommendation,
    }]
evaluate_coronary_artery_disease_schema = {
    'type': 'function',
    'function': {
        'name': 'evaluate_coronary_artery_disease',
        'description': 'Evaluate Coronary Artery Disease susceptibility from ldl_c, crp and lpa. Blood-only - no genetics dependency.',
        'parameters': {
            'type': 'object',
            'properties': {
                'ldl_c': {
                    'type': ['number', 'null'],
                    'description': 'ldl_c, mg/dL. Null if not tested.',
                },
                'crp': {
                    'type': ['number', 'null'],
                    'description': 'crp, mg/L. Null if not tested.',
                },
                'lpa': {
                    'type': ['number', 'null'],
                    'description': 'lpa, mg/dL. Null if not tested.',
                },
                'family_history': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Coronary Artery Disease', {}).get('family_history', []),
                    },
                    'description': 'Which of these the patient reports in family history.',
                },
                'past_history': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Coronary Artery Disease', {}).get('past_history', []),
                    },
                    'description': "Which of these are in the patient's own past medical history.",
                },
                'symptoms': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Coronary Artery Disease', {}).get('symptoms', []),
                    },
                    'description': 'Which of these symptoms the patient reports.',
                },
            },
            'required': ['ldl_c', 'crp', 'lpa', 'family_history', 'past_history', 'symptoms'],
            'additionalProperties': False,
        },
        'strict': True,
    },
}

def evaluate_asthma(labs, patient, symptoms, family_history, past_history):
    # 2. Pull values from labs / patient
    eosinophils = labs.get("eosinophils")
    ige = labs.get("ige")

    if eosinophils is None and ige is None:
        return [{
            "Condition": "Asthma",
            "Category": INSUFFICIENT_DATA,
            "Values": "",
            "TriggeredValues": "",
            "PartialTriggered": "",
        }]

    # 3. Check if values are abnormal
    eos_flag = is_elevated(eosinophils, THRESHOLDS["eosinophils_high_asthma"])
    ige_flag = is_above(ige, THRESHOLDS["ige_high_asthma"])
    eos_borderline_flag = is_elevated(eosinophils, THRESHOLDS2["eosinophils_borderline_high"])
    ige_borderline_flag = is_above(ige, THRESHOLDS2["ige_borderline_high"])
    
    # 4. Decide category
    triggered = []
    partial_triggered = []
    if (eos_flag or ige_flag) and (symptoms or family_history or past_history):
        category = "Early Pattern"
        _track(triggered, "eosinophils", eosinophils, THRESHOLDS["eosinophils_high_asthma"], ">=", eos_flag)
        _track(triggered, "ige", ige, THRESHOLDS["ige_high_asthma"], ">", ige_flag)
    
    elif (eos_borderline_flag or ige_borderline_flag):
        category = "Elevated susceptibility"
        _track(triggered, "eosinophils", eosinophils, THRESHOLDS2["eosinophils_borderline_high"], ">=", eos_borderline_flag)
        _track(triggered, "ige", ige, THRESHOLDS2["ige_borderline_high"], ">", ige_borderline_flag)
    else:
        category = "Typical"
        if eos_flag:
            _track(partial_triggered, "eosinophils", eosinophils, THRESHOLDS["eosinophils_high_asthma"], ">=", True)
        elif eos_borderline_flag:
            _track(partial_triggered, "eosinophils", eosinophils, THRESHOLDS2["eosinophils_borderline_high"], ">=", True)
        if ige_flag:
            _track(partial_triggered, "ige", ige, THRESHOLDS["ige_high_asthma"], ">", True)
        elif ige_borderline_flag:
            _track(partial_triggered, "ige", ige, THRESHOLDS2["ige_borderline_high"], ">", True)
    # --- Screening cadence ---
    screening = (
        "Discuss with a physician promptly; consider pulmonary function testing (spirometry) and allergy workup." if category == "Early Pattern"
        else "Repeat eosinophil count and IgE in 6-12 months, or sooner if respiratory symptoms develop." if category == "Elevated susceptibility"
        else ""
    )

    recommendation = screening
    if category == "Typical":
        abnormal_names = [n for n, f in (("Eosinophils", eos_flag or eos_borderline_flag),
                                          ("IgE", ige_flag or ige_borderline_flag)) if f]
        if abnormal_names:
            recommendation = (
                f"You have abnormal {', '.join(abnormal_names)}, but no risk factor. "
                "Repeat eosinophil count and IgE in 6-12 months, or sooner if respiratory symptoms develop."
            )

    return [{
        "Condition": "Asthma",
        "Category": category,
        "Values": _fmt_values(eosinophils=eosinophils, ige=ige),
        "TriggeredValues": ", ".join(triggered),
        "PartialTriggered": ", ".join(partial_triggered),
        "Screening": screening,
        "Recommendation": recommendation,
    }]
evaluate_asthma_schema = {
    'type': 'function',
    'function': {
        'name': 'evaluate_asthma',
        'description': 'Evaluate Asthma susceptibility from eosinophils, ige, neutrophils and crp. Blood-only - no genetics dependency.',
        'parameters': {
            'type': 'object',
            'properties': {
                'eosinophils': {
                    'type': ['number', 'null'],
                    'description': 'eosinophils, x10^9/L. Null if not tested.',
                },
                'ige': {
                    'type': ['number', 'null'],
                    'description': 'ige, IU/mL. Null if not tested.',
                },
                'family_history': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Asthma', {}).get('family_history', []),
                    },
                    'description': 'Which of these the patient reports in family history.',
                },
                'past_history': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Asthma', {}).get('past_history', []),
                    },
                    'description': "Which of these are in the patient's own past medical history.",
                },
                'symptoms': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Asthma', {}).get('symptoms', []),
                    },
                    'description': 'Which of these symptoms the patient reports.',
                },
            },
            'required': ['eosinophils', 'ige', 'family_history', 'past_history', 'symptoms'],
            'additionalProperties': False,
        },
        'strict': True,
    },
}

def evaluate_allergic_rhinitis(labs, patient, symptoms, family_history, past_history):
    # 2. Pull values from labs / patient
    eosinophils = labs.get("eosinophils")
    ige = labs.get("ige")

    if eosinophils is None and ige is None:
        return [{"Condition": "Rhinitis", "Category": INSUFFICIENT_DATA, "Values": "", "TriggeredValues": "", "PartialTriggered": ""}]

    # 3. Check if values are abnormal
    eos_flag = in_range(eosinophils, THRESHOLDS["eosinophils_high_rhinitis"] , THRESHOLDS["eosinophils_urgent_rhinitis"])
    ige_flag = is_above(ige, THRESHOLDS["ige_high_rhinitis"])
    eos_urgent_flag = is_above(eosinophils, THRESHOLDS["eosinophils_urgent_rhinitis"])

    # 4. Decide category
    triggered = []
    partial_triggered = []
    if ((eos_flag or ige_flag) and (symptoms or family_history or past_history)) or symptoms:
            category = "Early Pattern"
            _track(triggered, "eosinophils", eosinophils, THRESHOLDS["eosinophils_high_rhinitis"], ">=", eos_flag)
            _track(triggered, "ige", ige, THRESHOLDS["ige_high_rhinitis"], ">", ige_flag)
    elif (eos_flag or ige_flag):
            category = "Elevated susceptibility"
            _track(triggered, "eosinophils", eosinophils, THRESHOLDS["eosinophils_high_rhinitis"], ">=", eos_flag)
            _track(triggered, "ige", ige, THRESHOLDS["ige_high_rhinitis"], ">", ige_flag)
    else:
        category = "Typical"
        _track(partial_triggered, "eosinophils", eosinophils, THRESHOLDS["eosinophils_high_rhinitis"], ">=", eos_flag)
        _track(partial_triggered, "ige", ige, THRESHOLDS["ige_high_rhinitis"], ">", ige_flag)

    # --- Screening cadence ---
    screening = (
        "Discuss with a physician; consider allergy workup (skin prick/specific IgE testing) and ENT referral if symptoms persist" if category == "Early Pattern"
        else "Repeat eosinophil count and IgE in 6-12 months, or sooner if symptoms develop" if category == "Elevated susceptibility"
        else ""
    )
    if eos_urgent_flag:
        screening += (" Absolute eosinophil count >=1.5 x10^9/L (>=1,500 cells/uL) needs prompt medical review.")
    recommendation = screening

    return [{
        "Condition": "Rhinitis",
        "Category": category,
        "Values": _fmt_values(eosinophils=eosinophils, ige=ige),
        "TriggeredValues": ", ".join(triggered),
        "PartialTriggered": ", ".join(partial_triggered),
        "Screening": screening,
        "Recommendation": recommendation,
    }]
evaluate_allergic_rhinitis_schema = {
    'type': 'function',
    'function': {
        'name': 'evaluate_allergic_rhinitis',
        'description': 'Evaluate Rhinitis susceptibility from eosinophil count and ige. Blood-only - no genetics dependency.',
        'parameters': {
            'type': 'object',
            'properties': {
                'eosinophils': {
                    'type': ['number', 'null'],
                    'description': 'eosinophils, x10^9/L. Null if not tested.',
                },
                'ige': {
                    'type': ['number', 'null'],
                    'description': 'ige, IU/mL. Null if not tested.',
                },
                'family_history': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Rhinitis', {}).get('family_history', []),
                    },
                    'description': 'Which of these the patient reports in family history.',
                },
                'past_history': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Rhinitis', {}).get('past_history', []),
                    },
                    'description': "Which of these are in the patient's own past medical history.",
                },
                'symptoms': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Rhinitis', {}).get('symptoms', []),
                    },
                    'description': 'Which of these symptoms the patient reports.',
                },
            },
            'required': ['eosinophils', 'ige', 'family_history', 'past_history', 'symptoms'],
            'additionalProperties': False,
        },
        'strict': True,
    },
}

def evaluate_nafld(labs, patient, symptoms, family_history, past_history):
    # 2. Pull values from labs / patient
    alt = labs.get("alt")
    ast = labs.get("ast")
    ggt = labs.get("ggt")
    triglycerides = labs.get("triglycerides")
    hba1c = labs.get("hba1c")
    hdl_c = labs.get("hdl_c")
    # platelets = labs.get("platelets")
    non_hdl_c = labs.get("non_hdl_c")
    fib4 = labs.get("fib4")
    age = get_age(patient)
    ast_alt_ratio = labs.get("ast/alt")

    if fib4 is None:
        return [{"Condition": "NAFLD", "Category": INSUFFICIENT_DATA, "Values": "", "TriggeredValues": "", "PartialTriggered": ""}]

    # 3. Check if values are abnormal
    alt_threshold = THRESHOLDS["alt_high_men"] if is_male(patient) else THRESHOLDS["alt_high_women"]
    alt_flag = is_above(alt, alt_threshold)

    # ast_alt_ratio = None
    # if _to_float(ast) is not None and _to_float(alt) not in (None, 0):
    #     ast_alt_ratio = _to_float(ast) / _to_float(alt)
    ast_alt_ratio_flag = is_above(ast_alt_ratio, THRESHOLDS["ast_alt_ratio_low"])

    ggt_flag = is_above(ggt, THRESHOLDS["ggt_high"])
    tg_flag = is_elevated(triglycerides, THRESHOLDS["triglycerides_high"])
    hba1c_risk_flag = is_elevated(hba1c, THRESHOLDS2["hba1c_borderline_low"])  # >=5.7: risk marker
    hba1c_flag = is_elevated(hba1c, THRESHOLDS["hba1c_high_nafld"])  # >=6.5: diabetes

    hdl_threshold = THRESHOLDS["hdl_low_men"] if is_male(patient) else THRESHOLDS["hdl_low_women"]
    hdl_c_flag = is_below(hdl_c, hdl_threshold)

    non_hdl_c_flag = is_above(non_hdl_c, THRESHOLDS["non_hdl_high"])

     # FIB-4 score: >= 1.30 (age 35-65), or >= 2.0 if age >= 65
    # fib4 = fib4_score(age, ast, platelets, alt)
    fib4_threshold = THRESHOLDS2["fib4_high_65_plus"] if (age is not None and age >= 65) else THRESHOLDS2["fib4_high_35_65"]
    # fib4_flag = fib4 is not None and fib4 >= fib4_threshold
    fib4_flag = is_elevated(fib4, fib4_threshold)
    fib4_high = is_elevated(fib4,THRESHOLDS["FIB4_ELEVATED"])

    # count of: alt, ast/alt ratio, triglycerides, hdl, hba1c-risk (>=5.7)
    metabolic_count = sum([alt_flag, ast_alt_ratio_flag, tg_flag, hdl_c_flag, hba1c_risk_flag, non_hdl_c_flag])

    # --- Risk context: BMI or waist, diabetes ---
    bmi = get_bmi(patient)
    waist = get_waist(patient)
    bmi_flag = is_elevated(bmi, THRESHOLDS["bmi_adult"])
    diabetes_context = hba1c_flag or ("Type 2 diabetes" in family_history)
    risk_context = bmi_flag or diabetes_context

    # 4. Decide category
    triggered = []
    partial_triggered = []
    if fib4_high or (fib4_high and (alt_flag or ast_alt_ratio_flag or ggt_flag or tg_flag
            or hba1c_flag or hdl_c_flag or non_hdl_c_flag or symptoms or family_history or past_history or risk_context)):
        category = "Significant Pattern"
        _track(triggered, "alt", alt, alt_threshold, ">", alt_flag)
        _track(triggered, "ggt", ggt, THRESHOLDS["ggt_high"], ">", ggt_flag)
        _track(triggered, "triglycerides", triglycerides, THRESHOLDS["triglycerides_high"], ">=", tg_flag)
        _track(triggered, "hba1c", hba1c, THRESHOLDS["hba1c_high_nafld"], ">=", hba1c_flag)
        _track(triggered, "hdl_c", hdl_c, hdl_threshold, "<=", hdl_c_flag)
        _track(triggered, "non_hdl_c", non_hdl_c, THRESHOLDS["non_hdl_high"], ">", non_hdl_c_flag)
        _track(triggered, "fib4", fib4, THRESHOLDS["FIB4_ELEVATED"], ">=", fib4_high)
        _track(triggered, "ast/alt", ast_alt_ratio, THRESHOLDS["ast_alt_ratio_low"], ">", ast_alt_ratio_flag)
        _track(triggered, "bmi", bmi, THRESHOLDS["bmi_adult"], ">=", bmi_flag)
    elif fib4_flag or (fib4_flag and (alt_flag or ast_alt_ratio_flag or tg_flag or hdl_c_flag or hba1c_flag or symptoms or family_history or past_history or risk_context)):
        category = "Early Pattern"
        _track(triggered, "alt", alt, alt_threshold, ">", alt_flag)
        _track(triggered, "ast/alt", ast_alt_ratio, THRESHOLDS["ast_alt_ratio_low"], ">", ast_alt_ratio_flag)
        _track(triggered, "fib4", fib4, fib4_threshold, ">=", fib4_flag)
        _track(triggered, "triglycerides", triglycerides, THRESHOLDS["triglycerides_high"], ">=", tg_flag)
        _track(triggered, "hba1c", hba1c, THRESHOLDS["hba1c_high_nafld"], ">=", hba1c_flag)
        _track(triggered, "hdl_c", hdl_c, hdl_threshold, "<=", hdl_c_flag)
        _track(triggered, "bmi", bmi, THRESHOLDS["bmi_adult"], ">=", bmi_flag)
    elif (not fib4_flag) and (not fib4_high) and metabolic_count >= 2:
        category = "Elevated susceptibility"
        _track(triggered, "ast/alt", ast_alt_ratio, THRESHOLDS["ast_alt_ratio_low"], ">", ast_alt_ratio_flag)
        _track(triggered, "triglycerides", triglycerides, THRESHOLDS["triglycerides_high"], ">=", tg_flag)
        _track(triggered, "hdl_c", hdl_c, hdl_threshold, "<=", hdl_c_flag)
        _track(triggered, "hba1c", hba1c, THRESHOLDS2["hba1c_borderline_low"], ">=", hba1c_risk_flag)
        _track(triggered, "bmi", bmi, THRESHOLDS["bmi_adult"], ">=", bmi_flag)
    else:
        category = "Typical"
        _track(partial_triggered, "alt", alt, alt_threshold, ">", alt_flag)
        _track(partial_triggered, "ggt", ggt, THRESHOLDS["ggt_high"], ">", ggt_flag)
        _track(partial_triggered, "triglycerides", triglycerides, THRESHOLDS["triglycerides_high"], ">=", tg_flag)
        _track(partial_triggered, "hba1c", hba1c, THRESHOLDS["hba1c_high_nafld"], ">=", hba1c_flag)
        _track(partial_triggered, "hdl_c", hdl_c, hdl_threshold, "<=", hdl_c_flag)
        _track(partial_triggered, "non_hdl_c", non_hdl_c, THRESHOLDS["non_hdl_high"], ">", non_hdl_c_flag)
        _track(partial_triggered, "fib4", fib4, fib4_threshold, ">=", fib4_flag)
        _track(partial_triggered, "fib4", fib4, THRESHOLDS["FIB4_ELEVATED"], ">=", fib4_high)
        _track(partial_triggered, "ast/alt", ast_alt_ratio, THRESHOLDS["ast_alt_ratio_low"], ">", ast_alt_ratio_flag)
        _track(partial_triggered, "bmi", bmi, THRESHOLDS["bmi_adult"], ">=", bmi_flag)


    # --- Recommendation text ---
    recommendation = (
        "See a GP or hepatologist soon" if category == "Significant Pattern"
        else "Discuss with a GP; FibroScan or ELF is the usual next step" if category == "Early Pattern"
        else "No action now; repeat in 1-3 years if risk factors exist, or sooner if risk factors increase" if category == "Elevated susceptibility"
        else ""
    )

    return [{
        "Condition": "NAFLD",
        "Category": category,
        "Values": _fmt_values(alt=alt, ast=ast, ast_alt_ratio=ast_alt_ratio, ggt=ggt, triglycerides=triglycerides, hba1c=hba1c, hdl_c=hdl_c, non_hdl_c=non_hdl_c, fib4=fib4),
        "TriggeredValues": ", ".join(triggered),
        "PartialTriggered": ", ".join(partial_triggered),
        "Screening": recommendation,
        "Recommendation": recommendation,
    }]
evaluate_nafld_schema = {
    'type': 'function',
    'function': {
        'name': 'evaluate_nafld',
        'description': 'Evaluate NAFLD susceptibility from liver enzymes, lipid panel, hba1c and fib4. Age affects which fib4 threshold tier applies; sex affects the alt and hdl thresholds used. Blood-only - no genetics dependency.',
        'parameters': {
            'type': 'object',
            'properties': {
                'alt': {
                    'type': ['number', 'null'],
                    'description': 'alt, U/L. Null if not tested.',
                },
                'ast': {
                    'type': ['number', 'null'],
                    'description': 'ast, U/L. Null if not tested.',
                },
                'ggt': {
                    'type': ['number', 'null'],
                    'description': 'ggt, U/L. Null if not tested.',
                },
                'triglycerides': {
                    'type': ['number', 'null'],
                    'description': 'triglycerides, mg/dL. Null if not tested.',
                },
                'hba1c': {
                    'type': ['number', 'null'],
                    'description': 'hba1c, %. Null if not tested.',
                },
                'hdl_c': {
                    'type': ['number', 'null'],
                    'description': 'hdl_c, mg/dL. Null if not tested.',
                },
                'non_hdl_c': {
                    'type': ['number', 'null'],
                    'description': 'non_hdl_c, mg/dL. Null if not tested.',
                },
                'fib4': {
                    'type': ['number', 'null'],
                    'description': 'fib4, score. Null if not tested.',
                },
                'ast_alt_ratio': {
                    'type': ['number', 'null'],
                    'description': "ast/alt ratio. Null if not tested. NOTE: the labs dict key this function reads is the literal string \"ast/alt\" (not \"ast_alt_ratio\").",
                },
                'age': {
                    'type': 'integer',
                    'description': "Patient's age in years.",
                },
                'sex': {
                    'type': 'string',
                    'enum': ['male', 'female'],
                    'description': "Patient's biological sex.",
                },
                'family_history': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('NAFLD', {}).get('family_history', []),
                    },
                    'description': 'Which of these the patient reports in family history.',
                },
                'past_history': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('NAFLD', {}).get('past_history', []),
                    },
                    'description': "Which of these are in the patient's own past medical history.",
                },
                'symptoms': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('NAFLD', {}).get('symptoms', []),
                    },
                    'description': 'Which of these symptoms the patient reports.',
                },
            },
            'required': ['alt', 'ast', 'ggt', 'triglycerides', 'hba1c', 'hdl_c', 'non_hdl_c', 'fib4', 'ast_alt_ratio', 'age', 'sex', 'family_history', 'past_history', 'symptoms'],
            'additionalProperties': False,
        },
        'strict': True,
    },
}

def evaluate_inflammatory_bowel_disease(labs, patient, symptoms, family_history, past_history):
    # 2. Pull values from labs / patient
    crp = labs.get("crp")
    esr = labs.get("esr")
    platelets = labs.get("platelets")
    hemoglobin = labs.get("hemoglobin")
    albumin = labs.get("albumin")
    wbc = labs.get("wbc")
    mcv = labs.get("mcv")
    rdw = labs.get("rdw")
    Globulin = labs.get("Globulin")
    nlr = labs.get("nlr")
    plr = labs.get("plr")
    lmr = labs.get("lmr")

    if any(v is None for v in (crp, esr, platelets, hemoglobin, albumin, wbc, mcv, rdw, Globulin, nlr, plr, lmr)):
        return [{"Condition": "Inflammatory Bowel Disease", "Category": INSUFFICIENT_DATA, "Values": "", "TriggeredValues": "", "PartialTriggered": ""}]

    # 3. Check if values are abnormal
    crp_flag = is_above(crp, THRESHOLDS["crp_high_ibd"])
    esr_flag = is_above(esr, THRESHOLDS["esr_high_ibd"])
    platelets_flag = is_above(platelets, THRESHOLDS["platelets_high_ibd"])
    hemoglobin_threshold = THRESHOLDS["hemoglobin_low_men"] if is_male(patient) else THRESHOLDS["hemoglobin_low_women"]
    hemoglobin_flag = is_below(hemoglobin, hemoglobin_threshold)
    albumin_flag = is_below(albumin, THRESHOLDS["albumin_low"])
    wbc_flag = is_above(wbc, THRESHOLDS["wbc_high"])
    mcv_flag = is_below(mcv, THRESHOLDS["mcv_low"])
    rdw_flag = is_above(rdw, THRESHOLDS["rdw_high"])
    mcv_rdw_abnormal_flag = mcv_flag and rdw_flag
    Globulin_flag = is_above(Globulin, THRESHOLDS["globulin_high"])
    nlr_flag = is_above(nlr, THRESHOLDS["nlr_high"])
    plr_flag = is_above(plr, THRESHOLDS["plr_high"])
    lmr_flag = is_above(lmr, THRESHOLDS["lmr_high"])
    nlr_plr_lmr_flag = nlr_flag and plr_flag and lmr_flag

    crp_borderline_flag = in_range(crp, THRESHOLDS2["crp_borderline_low"], THRESHOLDS2["crp_borderline_high"])
    esr_borderline_flag = is_above(esr, THRESHOLDS2["esr_borderline"])

    # 4. Decide category
    triggered = []
    partial_triggered = []
    if (crp_flag and esr_flag and platelets_flag
            and hemoglobin_flag and nlr_plr_lmr_flag and albumin_flag and Globulin_flag
            and wbc_flag and mcv_rdw_abnormal_flag) or (crp_flag and esr_flag and platelets_flag
            and hemoglobin_flag and nlr_plr_lmr_flag and albumin_flag and Globulin_flag
            and wbc_flag and mcv_rdw_abnormal_flag) and (symptoms or family_history or past_history):
        category = "Significant Pattern"
        _track(triggered, "crp", crp, THRESHOLDS["crp_high_ibd"], ">", crp_flag)
        _track(triggered, "esr", esr, THRESHOLDS["esr_high_ibd"], ">", esr_flag)
        _track(triggered, "platelets", platelets, THRESHOLDS["platelets_high_ibd"], ">", platelets_flag)
        _track(triggered, "hemoglobin", hemoglobin, hemoglobin_threshold, "<", hemoglobin_flag)
        _track(triggered, "albumin", albumin, THRESHOLDS["albumin_low"], "<", albumin_flag)
        _track(triggered, "wbc", wbc, THRESHOLDS["wbc_high"], ">", wbc_flag)
        _track(triggered, "mcv", mcv, THRESHOLDS["mcv_low"], "<", mcv_flag)
        _track(triggered, "rdw", rdw, THRESHOLDS["rdw_high"], ">", rdw_flag)
        _track(triggered, "nlr", nlr, THRESHOLDS["nlr_high"], ">", nlr_flag)
        _track(triggered, "plr", plr, THRESHOLDS["plr_high"], ">", plr_flag)
        _track(triggered, "lmr", lmr, THRESHOLDS["lmr_high"], ">", lmr_flag)
        _track(triggered, "Globulin", Globulin, THRESHOLDS["globulin_high"], ">", Globulin_flag)
        
    elif (crp_borderline_flag and esr_borderline_flag and platelets_flag
                and hemoglobin_flag and albumin_flag and wbc_flag and mcv_rdw_abnormal_flag) or (crp_borderline_flag and esr_borderline_flag and platelets_flag
            and hemoglobin_flag and albumin_flag and wbc_flag and mcv_rdw_abnormal_flag and (symptoms or family_history or past_history)):
        category = "Early Pattern"
        _track_range(triggered, "crp", crp, THRESHOLDS2["crp_borderline_low"], THRESHOLDS2["crp_borderline_high"], crp_borderline_flag)
        _track(triggered, "esr", esr, THRESHOLDS2["esr_borderline"], ">", esr_borderline_flag)
        _track(triggered, "platelets", platelets, THRESHOLDS["platelets_high_ibd"], ">", platelets_flag)
        _track(triggered, "hemoglobin", hemoglobin, hemoglobin_threshold, "<", hemoglobin_flag)
        _track(triggered, "albumin", albumin, THRESHOLDS["albumin_low"], "<", albumin_flag)
        _track(triggered, "wbc", wbc, THRESHOLDS["wbc_high"], ">", wbc_flag)
        _track(triggered, "mcv", mcv, THRESHOLDS["mcv_low"], "<", mcv_flag)
        _track(triggered, "rdw", rdw, THRESHOLDS["rdw_high"], ">", rdw_flag)   
    else:
        category = "Typical"
        if crp_flag:
            _track(partial_triggered, "crp", crp, THRESHOLDS["crp_high_ibd"], ">", crp_flag)
        elif crp_borderline_flag:
            _track_range(partial_triggered, "crp", crp, THRESHOLDS2["crp_borderline_low"], THRESHOLDS2["crp_borderline_high"], crp_borderline_flag)
        if esr_flag:
            _track(partial_triggered, "esr", esr, THRESHOLDS["esr_high_ibd"], ">", esr_flag)
        elif esr_borderline_flag:
            _track(partial_triggered, "esr", esr, THRESHOLDS2["esr_borderline"], ">", esr_borderline_flag)
        _track(partial_triggered, "platelets", platelets, THRESHOLDS["platelets_high_ibd"], ">", platelets_flag)
        _track(partial_triggered, "hemoglobin", hemoglobin, hemoglobin_threshold, "<", hemoglobin_flag)
        _track(partial_triggered, "albumin", albumin, THRESHOLDS["albumin_low"], "<", albumin_flag)
        _track(partial_triggered, "wbc", wbc, THRESHOLDS["wbc_high"], ">", wbc_flag)
        _track(partial_triggered, "mcv", mcv, THRESHOLDS["mcv_low"], "<", mcv_flag)
        _track(partial_triggered, "rdw", rdw, THRESHOLDS["rdw_high"], ">", rdw_flag)
        _track(partial_triggered, "nlr", nlr, THRESHOLDS["nlr_high"], ">", nlr_flag)
        _track(partial_triggered, "plr", plr, THRESHOLDS["plr_high"], ">", plr_flag)
        _track(partial_triggered, "lmr", lmr, THRESHOLDS["lmr_high"], ">", lmr_flag)
        _track(partial_triggered, "Globulin", Globulin, THRESHOLDS["globulin_high"], ">", Globulin_flag)
 
    return [{
        "Condition": "Inflammatory Bowel Disease",
        "Category": category,
        "Values": _fmt_values(crp=crp, esr=esr, platelets=platelets, hemoglobin=hemoglobin, albumin=albumin, wbc=wbc, mcv=mcv, rdw=rdw, nlr=nlr, plr=plr, lmr=lmr, globulin=Globulin),
        "TriggeredValues": ", ".join(triggered),
        "PartialTriggered": ", ".join(partial_triggered)
    }]
evaluate_inflammatory_bowel_disease_schema = {
    'type': 'function',
    'function': {
        'name': 'evaluate_inflammatory_bowel_disease',
        'description': 'Evaluate Inflammatory Bowel Disease susceptibility from crp, esr, platelets, hemoglobin, albumin, wbc, mcv, rdw, globulin and the nlr, plr, lmr ratios. Sex affects the hemoglobin threshold used. Blood-only - no genetics dependency.',
        'parameters': {
            'type': 'object',
            'properties': {
                'crp': {
                    'type': ['number', 'null'],
                    'description': 'crp, mg/L. Null if not tested.',
                },
                'esr': {
                    'type': ['number', 'null'],
                    'description': 'esr, mm/hr. Null if not tested.',
                },
                'platelets': {
                    'type': ['number', 'null'],
                    'description': 'platelets, x10^3/uL. Null if not tested.',
                },
                'hemoglobin': {
                    'type': ['number', 'null'],
                    'description': 'hemoglobin, g/dL. Null if not tested.',
                },
                'albumin': {
                    'type': ['number', 'null'],
                    'description': 'albumin, g/dL. Null if not tested.',
                },
                'wbc': {
                    'type': ['number', 'null'],
                    'description': 'wbc, cells/cu.mm. Null if not tested.',
                },
                'mcv': {
                    'type': ['number', 'null'],
                    'description': 'mcv, fL. Null if not tested.',
                },
                'rdw': {
                    'type': ['number', 'null'],
                    'description': 'rdw, %. Null if not tested.',
                },
                'globulin': {
                    'type': ['number', 'null'],
                    'description': 'globulin, g/dL. Null if not tested.',
                },
                'nlr': {
                    'type': ['number', 'null'],
                    'description': 'nlr, ratio. Null if not tested.',
                },
                'plr': {
                    'type': ['number', 'null'],
                    'description': 'platelet/lymphocyte ratio. Null if not tested. NOTE: the labs dict key this function reads is the literal string "platelet/lymphocyte_ratio" (not "plr") - whatever assembles labs from this schema\'s args must map this parameter to that key.',
                },
                'lmr': {
                    'type': ['number', 'null'],
                    'description': 'lymphocyte/monocyte ratio. Null if not tested. NOTE: the labs dict key this function reads is the literal string "lymphocyte/monocyte_ratio" (not "lmr") - whatever assembles labs from this schema\'s args must map this parameter to that key.',
                },
                'sex': {
                    'type': 'string',
                    'enum': ['male', 'female'],
                    'description': "Patient's biological sex.",
                },
                'family_history': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Inflammatory Bowel Disease', {}).get('family_history', []),
                    },
                    'description': 'Which of these the patient reports in family history.',
                },
                'past_history': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Inflammatory Bowel Disease', {}).get('past_history', []),
                    },
                    'description': "Which of these are in the patient's own past medical history.",
                },
                'symptoms': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Inflammatory Bowel Disease', {}).get('symptoms', []),
                    },
                    'description': 'Which of these symptoms the patient reports.',
                },
            },
            'required': ['crp', 'esr', 'platelets', 'hemoglobin', 'albumin', 'wbc', 'mcv', 'rdw', 'globulin', 'nlr', 'plr', 'lmr', 'sex', 'family_history', 'past_history', 'symptoms'],
            'additionalProperties': False,
        },
        'strict': True,
    },
}

def evaluate_hereditary_hemochromatosis(labs, patient, symptoms, family_history, past_history):
    # 2. Pull values from labs / patient
    tsat = labs.get("transferrin_saturation")
    ferritin = labs.get("ferritin")

    if tsat is None or ferritin is None:
        return [{"Condition": "Hereditary Hemochromatosis", "Category": INSUFFICIENT_DATA, "Values": "", "TriggeredValues": "", "PartialTriggered": ""}]

    # 3. Check if values are abnormal
    tsat_threshold = THRESHOLDS["tsat_high_men"] if is_male(patient) else THRESHOLDS["tsat_high_women"]
    tsat_flag = is_above(tsat, tsat_threshold)

    ferritin_threshold = THRESHOLDS["ferritin_high_men"] if is_male(patient) else THRESHOLDS["ferritin_high_premeno_women"]
    ferritin_flag = is_above(ferritin, ferritin_threshold)

    # 4. Decide category
    triggered = []
    partial_triggered = []
    if tsat_flag and ferritin_flag or (tsat_flag and ferritin_flag and (symptoms or family_history or past_history)):
        category = "Significant Pattern"
        _track(triggered, "transferrin_saturation", tsat, tsat_threshold, ">", tsat_flag)
        _track(triggered, "ferritin", ferritin, ferritin_threshold, ">", ferritin_flag)
    else:
        category = "Typical"
        _track(partial_triggered, "transferrin_saturation", tsat, tsat_threshold, ">", tsat_flag)
        _track(partial_triggered, "ferritin", ferritin, ferritin_threshold, ">", ferritin_flag)

    return [{
        "Condition": "Hereditary Hemochromatosis",
        "Category": category,
        "Values": _fmt_values(transferrin_saturation=tsat, ferritin=ferritin),
        "TriggeredValues": ", ".join(triggered),
        "PartialTriggered": ", ".join(partial_triggered)
    }]
evaluate_hereditary_hemochromatosis_schema = {
    'type': 'function',
    'function': {
        'name': 'evaluate_hereditary_hemochromatosis',
        'description': 'Evaluate Hereditary Hemochromatosis susceptibility from transferrin saturation and ferritin. Sex affects both thresholds used. Blood-only - no genetics dependency.',
        'parameters': {
            'type': 'object',
            'properties': {
                'transferrin_saturation': {
                    'type': ['number', 'null'],
                    'description': 'transferrin_saturation, %. Null if not tested.',
                },
                'ferritin': {
                    'type': ['number', 'null'],
                    'description': 'ferritin, ng/mL. Null if not tested.',
                },
                'sex': {
                    'type': 'string',
                    'enum': ['male', 'female'],
                    'description': "Patient's biological sex.",
                },
                'family_history': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Hereditary Hemochromatosis', {}).get('family_history', []),
                    },
                    'description': 'Which of these the patient reports in family history.',
                },
                'past_history': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Hereditary Hemochromatosis', {}).get('past_history', []),
                    },
                    'description': "Which of these are in the patient's own past medical history.",
                },
                'symptoms': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Hereditary Hemochromatosis', {}).get('symptoms', []),
                    },
                    'description': 'Which of these symptoms the patient reports.',
                },
            },
            'required': ['transferrin_saturation', 'ferritin', 'sex', 'family_history', 'past_history', 'symptoms'],
            'additionalProperties': False,
        },
        'strict': True,
    },
}

def evaluate_eczema(labs, patient, symptoms, family_history, past_history):
    # 2. Pull values from labs / patient
    eosinophils = labs.get("eosinophils")
    ige = labs.get("ige")
    crp = labs.get("crp")
    esr = labs.get("esr")

    if eosinophils is None or ige is None or crp is None or esr is None:
        return [{"Condition": "Eczema", "Category": INSUFFICIENT_DATA, "Values": "", "TriggeredValues": "", "PartialTriggered": ""}]

    # 3. Check if values are abnormal
    eos_flag = is_elevated(eosinophils, THRESHOLDS["eosinophils_high_eczema"])
    ige_flag = is_above(ige, THRESHOLDS["ige_high_eczema"])
    crp_flag = is_above(crp, THRESHOLDS["crp_high_skin"])
    esr_flag = is_above(esr, THRESHOLDS["esr_high_eczema"])

    # 4. Decide category
    triggered = []
    partial_triggered = []
    if eos_flag and ige_flag and crp_flag and esr_flag or (eos_flag and ige_flag and crp_flag and esr_flag and (symptoms or family_history or past_history)):
        category = "Significant Pattern"
        _track(triggered, "eosinophils", eosinophils, THRESHOLDS["eosinophils_high_eczema"], ">=", eos_flag)
        _track(triggered, "ige", ige, THRESHOLDS["ige_high_eczema"], ">", ige_flag)
        _track(triggered, "crp", crp, THRESHOLDS["crp_high_skin"], ">", crp_flag)
        _track(triggered, "esr", esr, THRESHOLDS["esr_high_eczema"], ">", esr_flag)
    else:
        category = "Typical"
        _track(partial_triggered, "eosinophils", eosinophils, THRESHOLDS["eosinophils_high_eczema"], ">=", eos_flag)
        _track(partial_triggered, "ige", ige, THRESHOLDS["ige_high_eczema"], ">", ige_flag)
        _track(partial_triggered, "crp", crp, THRESHOLDS["crp_high_skin"], ">", crp_flag)
        _track(partial_triggered, "esr", esr, THRESHOLDS["esr_high_eczema"], ">", esr_flag)
               
    return [{
        "Condition": "Eczema",
        "Category": category,
        "Values": _fmt_values(eosinophils=eosinophils, ige=ige, crp=crp, esr=esr),
        "TriggeredValues": ", ".join(triggered),
        "PartialTriggered": ", ".join(partial_triggered)
    }]
evaluate_eczema_schema = {
    'type': 'function',
    'function': {
        'name': 'evaluate_eczema',
        'description': 'Evaluate Eczema susceptibility from eosinophil count, ige, crp and esr. Blood-only - no genetics dependency.',
        'parameters': {
            'type': 'object',
            'properties': {
                'eosinophils': {
                    'type': ['number', 'null'],
                    'description': 'eosinophils, x10^9/L. Null if not tested.',
                },
                'ige': {
                    'type': ['number', 'null'],
                    'description': 'ige, IU/mL. Null if not tested.',
                },
                'crp': {
                    'type': ['number', 'null'],
                    'description': 'crp, mg/L. Null if not tested.',
                },
                'esr': {
                    'type': ['number', 'null'],
                    'description': 'esr, mm/hr. Null if not tested.',
                },
                'family_history': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Eczema', {}).get('family_history', []),
                    },
                    'description': 'Which of these the patient reports in family history.',
                },
                'past_history': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Eczema', {}).get('past_history', []),
                    },
                    'description': "Which of these are in the patient's own past medical history.",
                },
                'symptoms': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Eczema', {}).get('symptoms', []),
                    },
                    'description': 'Which of these symptoms the patient reports.',
                },
            },
            'required': ['eosinophils', 'ige', 'crp', 'esr', 'family_history', 'past_history', 'symptoms'],
            'additionalProperties': False,
        },
        'strict': True,
    },
}

def evaluate_atopic_dermatitis(labs, patient, symptoms, family_history, past_history):
# 2. Pull values from labs / patient
    eosinophils = labs.get("eosinophils")
    ige = labs.get("ige")
    crp = labs.get("crp")
    esr = labs.get("esr")

    if eosinophils is None or ige is None or crp is None or esr is None:
        return [{"Condition": "Atopic Dermatitis", "Category": INSUFFICIENT_DATA, "Values": "", "TriggeredValues": "", "PartialTriggered": ""}]

    # 3. Check if values are abnormal
    eos_flag = is_elevated(eosinophils, THRESHOLDS["eosinophils_high_eczema"])
    ige_flag = is_above(ige, THRESHOLDS["ige_high_eczema"])
    crp_flag = is_above(crp, THRESHOLDS["crp_high_skin"])
    esr_flag = is_above(esr, THRESHOLDS["esr_high_eczema"])

    # 4. Decide category
    triggered = []
    partial_triggered = []
    if eos_flag and ige_flag and crp_flag and esr_flag or (eos_flag and ige_flag and crp_flag and esr_flag and (symptoms or family_history or past_history)):
        category = "Significant Pattern"
        _track(triggered, "eosinophils", eosinophils, THRESHOLDS["eosinophils_high_eczema"], ">=", eos_flag)
        _track(triggered, "ige", ige, THRESHOLDS["ige_high_eczema"], ">", ige_flag)
        _track(triggered, "crp", crp, THRESHOLDS["crp_high_skin"], ">", crp_flag)
        _track(triggered, "esr", esr, THRESHOLDS["esr_high_eczema"], ">", esr_flag)
    else:
        category = "Typical"
        _track(partial_triggered, "eosinophils", eosinophils, THRESHOLDS["eosinophils_high_eczema"], ">=", eos_flag)
        _track(partial_triggered, "ige", ige, THRESHOLDS["ige_high_eczema"], ">", ige_flag)
        _track(partial_triggered, "crp", crp, THRESHOLDS["crp_high_skin"], ">", crp_flag)
        _track(partial_triggered, "esr", esr, THRESHOLDS["esr_high_eczema"], ">", esr_flag)
        
    return [{
        "Condition": "Atopic Dermatitis",
        "Category": category,
        "Values": _fmt_values(eosinophils=eosinophils, ige=ige, crp=crp, esr=esr),
        "TriggeredValues": ", ".join(triggered),
        "PartialTriggered": ", ".join(partial_triggered)
    }]
evaluate_atopic_dermatitis_schema = {
    'type': 'function',
    'function': {
        'name': 'evaluate_atopic_dermatitis',
        'description': 'Evaluate Atopic Dermatitis susceptibility from eosinophil count, ige, crp and esr. Blood-only - no genetics dependency.',
        'parameters': {
            'type': 'object',
            'properties': {
                'eosinophils': {
                    'type': ['number', 'null'],
                    'description': 'eosinophils, x10^9/L. Null if not tested.',
                },
                'ige': {
                    'type': ['number', 'null'],
                    'description': 'ige, IU/mL. Null if not tested.',
                },
                'crp': {
                    'type': ['number', 'null'],
                    'description': 'crp, mg/L. Null if not tested.',
                },
                'esr': {
                    'type': ['number', 'null'],
                    'description': 'esr, mm/hr. Null if not tested.',
                },
                'family_history': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Atopic Dermatitis', {}).get('family_history', []),
                    },
                    'description': 'Which of these the patient reports in family history.',
                },
                'past_history': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Atopic Dermatitis', {}).get('past_history', []),
                    },
                    'description': "Which of these are in the patient's own past medical history.",
                },
                'symptoms': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Atopic Dermatitis', {}).get('symptoms', []),
                    },
                    'description': 'Which of these symptoms the patient reports.',
                },
            },
            'required': ['eosinophils', 'ige', 'crp', 'esr', 'family_history', 'past_history', 'symptoms'],
            'additionalProperties': False,
        },
        'strict': True,
    },
}

def evaluate_prostate_risk(labs,patient, symptoms, family_history, past_history):
    # Only evaluated for men aged 50+
    age = get_age(patient)
    if not (is_male(patient) and age is not None and age >= 50):
        return []
    
    psa = labs.get("total_psa")
    if psa is None:
        return [{"Condition": "Prostate Cancer", "Category": INSUFFICIENT_DATA, "Values": "", "TriggeredValues": "", "PartialTriggered": ""}]
      # 3. Check if values are abnormal
    psa_threshold = THRESHOLDS2["PSA_Borderline"]
    psa_flag = is_elevated(psa, psa_threshold)

    # 4. Decide category
    triggered = []
    partial_triggered = []
    if psa_flag:
        category = "Elevated susceptibility"
        _track(triggered, "total_psa", psa, psa_threshold, ">=", psa_flag)
    else:
        category = "Typical"

    return [{
        "Condition": "Prostate Cancer",
        "Category": category,
        "Values": _fmt_values(total_psa=psa),
        "TriggeredValues": ", ".join(triggered),
        "PartialTriggered": ", ".join(partial_triggered)
    }]
evaluate_prostate_risk_schema = {
    'type': 'function',
    'function': {
        'name': 'evaluate_prostate_risk',
        'description': 'Evaluate Prostate Cancer susceptibility from total_psa. Only evaluated for male patients aged 50+ (returns no result for anyone else). Blood-only - no genetics dependency.',
        'parameters': {
            'type': 'object',
            'properties': {
                'total_psa': {
                    'type': ['number', 'null'],
                    'description': 'total_psa, ng/mL. Null if not tested.',
                },
                'age': {
                    'type': 'integer',
                    'description': "Patient's age in years.",
                },
                'sex': {
                    'type': 'string',
                    'enum': ['male', 'female'],
                    'description': "Patient's biological sex.",
                },
                'family_history': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Prostate Cancer', {}).get('family_history', []),
                    },
                    'description': 'Which of these the patient reports in family history.',
                },
                'past_history': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Prostate Cancer', {}).get('past_history', []),
                    },
                    'description': "Which of these are in the patient's own past medical history.",
                },
                'symptoms': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Prostate Cancer', {}).get('symptoms', []),
                    },
                    'description': 'Which of these symptoms the patient reports.',
                },
            },
            'required': ['total_psa', 'age', 'sex', 'family_history', 'past_history', 'symptoms'],
            'additionalProperties': False,
        },
        'strict': True,
    },
}
def evaluate_Celiac_disease(labs, patient, symptoms, family_history, past_history):
    # 2. Pull values from labs / patient
    ttg = labs.get("ttg")
    if ttg is None:
        return [{"Condition": "Celiac Disease", "Category": INSUFFICIENT_DATA, "Values": "", "TriggeredValues": "", "PartialTriggered": ""}]

    # 3. Check if values are abnormal
    ttg_flag = is_above(ttg, THRESHOLDS["ttg_high"])

    ttg_borderline_threshold = THRESHOLDS2["ttg_borderline_high"]
    ttg_borderline_flag = is_elevated(ttg, ttg_borderline_threshold)

    # 4. Decide category
    triggered = []
    partial_triggered = []
    if ttg_flag or (ttg_flag and (symptoms or family_history or past_history)):
        category = "Significant Pattern"
        _track(triggered, "ttg", ttg, THRESHOLDS["ttg_high"], ">", ttg_flag)
    elif ttg_borderline_flag or (ttg_borderline_flag and (symptoms or family_history or past_history)):
        category = "Early Pattern"
        _track(triggered, "ttg", ttg, ttg_borderline_threshold, ">=", ttg_borderline_flag)
    else:
        category = "Typical"
        if ttg_flag:
            _track(triggered, "ttg", ttg, THRESHOLDS["ttg_high"], ">", ttg_flag)
        elif ttg_borderline_flag:
           _track(triggered, "ttg", ttg, ttg_borderline_threshold, ">=", ttg_borderline_flag)

    return [{
        "Condition": "Celiac Disease",
        "Category": category,
        "Values": _fmt_values(ttg=ttg),
        "TriggeredValues": ", ".join(triggered),
        "PartialTriggered": ", ".join(partial_triggered)
    }]
evaluate_celiac_disease_schema = {
    'type': 'function',
    'function': {
        'name': 'evaluate_celiac_disease',
        'description': 'Evaluate Celiac Disease susceptibility from tissue transglutaminase IgA (ttg-iga) levels and clinical history.',
        'parameters': {
            'type': 'object',
            'properties': {
                'ttg': {
                    'type': ['number', 'null'],
                    'description': 'ttg, AU/mL. Null if not tested.',
                },
                'family_history': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Celiac Disease', {}).get('family_history', []),
                    },
                    'description': 'Which of these the patient reports in family history.',
                },
                'past_history': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Celiac Disease', {}).get('past_history', []),
                    },
                    'description': "Which of these are in the patient's own past medical history.",
                },
                'symptoms': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Celiac Disease', {}).get('symptoms', []),
                    },
                    'description': 'Which of these symptoms the patient reports.',
                },
            },
            'required': ['ttg', 'family_history', 'past_history', 'symptoms'],
            'additionalProperties': False,
        },
        'strict': True,
    },
}

def evaluate_gilbert_syndrome(labs, patient, symptoms, family_history, past_history):
    total_bilirubin = labs.get("total_bilirubin")
    direct_bilirubin = labs.get("direct_bilirubin")
    indirect_bilirubin = labs.get("indirect_bilirubin")
    alt = labs.get("alt")
    ast = labs.get("ast")
    alp = labs.get("alp")
    ggt = labs.get("ggt")
    
    # Derive indirect bilirubin if it was not reported
    if _to_float(indirect_bilirubin) is None and _to_float(total_bilirubin) is not None \
            and _to_float(direct_bilirubin) is not None:
        indirect_bilirubin = round(_to_float(total_bilirubin) - _to_float(direct_bilirubin), 2)

    required = [total_bilirubin, direct_bilirubin, indirect_bilirubin, alt, ast, alp, ggt]
    if any(_to_float(v) is None for v in required):
        return [{"Condition": "Gilbert Syndrome", "Category": INSUFFICIENT_DATA,
                 "Values": "", "TriggeredValues": "", "PartialTriggered": "",
                 "Recommendation": "Please get a liver function test done (bilirubin split, ALT, AST, ALP, GGT)."}]


    total_bilirubin_borderline_flag = in_range(total_bilirubin,THRESHOLDS2["total_bilirubin_borderline"][0],THRESHOLDS2["total_bilirubin_borderline"][1])
    total_bilirubin_flag = in_range(total_bilirubin,THRESHOLDS["total_bilirubin"][0],THRESHOLDS["total_bilirubin"][1])

    direct_bilirubin_flag = is_below(direct_bilirubin, THRESHOLDS2["direct_bilirubin_lower"])
    indirect_bilirubin_flag = is_above(indirect_bilirubin, THRESHOLDS2["indirect_bilirubin_upper"])
    alt_normal = is_low(alt, THRESHOLDS2["alt_upper"])
    ast_normal = is_low(ast, THRESHOLDS2["ast_upper"])
    alp_normal = in_range(alp,THRESHOLDS2["alp_range"][0],THRESHOLDS2["alp_range"][1],)
    ggt_normal = in_range(ggt,THRESHOLDS2["ggt_lft_range"][0],THRESHOLDS2["ggt_lft_range"][1],)
    
    liver_enzyme = (alp_normal and ggt_normal and ast_normal and alt_normal)
    parameter_early = (liver_enzyme and total_bilirubin_borderline_flag and direct_bilirubin_flag and indirect_bilirubin_flag)
    parameter_sig = ((liver_enzyme and total_bilirubin_flag and direct_bilirubin_flag and indirect_bilirubin_flag))
    
    triggered = []
    partial_triggered = []
    if parameter_sig or (parameter_early and (symptoms or  family_history or past_history)):
        category = "Significant Pattern"
    elif parameter_early:
        category = "Early Pattern"
    else:
        category = "Typical"
    
    if category in ("Significant Pattern", "Early Pattern"):
        if total_bilirubin_flag:
            _track_range(triggered, "total_bilirubin", total_bilirubin, THRESHOLDS["total_bilirubin"][0],THRESHOLDS["total_bilirubin"][1], True)
        elif total_bilirubin_borderline_flag:
            _track_range(triggered, "total_bilirubin", total_bilirubin, THRESHOLDS2["total_bilirubin_borderline"][0],THRESHOLDS2["total_bilirubin_borderline"][1], True)
        _track(triggered, "indirect_bilirubin", indirect_bilirubin, THRESHOLDS2["indirect_bilirubin_upper"], ">", indirect_bilirubin_flag)
        _track(triggered, "direct_bilirubin", direct_bilirubin, THRESHOLDS2["direct_bilirubin_lower"], "<", direct_bilirubin_flag)

    # --- Partial: abnormal markers when the full pattern was not met ---
    else:
        if total_bilirubin_flag:
            _track_range(partial_triggered, "total_bilirubin", total_bilirubin, THRESHOLDS["total_bilirubin"][0],THRESHOLDS["total_bilirubin"][1], True)
        elif total_bilirubin_borderline_flag:
            _track_range(partial_triggered, "total_bilirubin", total_bilirubin, THRESHOLDS2["total_bilirubin_borderline"][0],THRESHOLDS2["total_bilirubin_borderline"][1], True)
        _track(partial_triggered, "indirect_bilirubin", indirect_bilirubin, THRESHOLDS2["indirect_bilirubin_upper"], ">", indirect_bilirubin_flag)
        _track(partial_triggered, "direct_bilirubin", direct_bilirubin, THRESHOLDS2["direct_bilirubin_lower"], "<", direct_bilirubin_flag)
        # Abnormal enzymes explain why it is not Gilbert-like
        _track(partial_triggered, "alt", alt, THRESHOLDS2["alt_upper"], ">", not alt_normal)
        _track(partial_triggered, "ast", ast,  THRESHOLDS2["ast_upper"], ">", not ast_normal)
        _track_range(partial_triggered, "alp", alp, THRESHOLDS2["alp_range"][0],THRESHOLDS2["alp_range"][1], not alp_normal)
        _track_range(partial_triggered, "ggt", ggt, THRESHOLDS2["ggt_lft_range"][0],THRESHOLDS2["ggt_lft_range"][1], not ggt_normal)

    return [{
            "Condition": "Gilbert Syndrome",
            "Category": category,
            "Values": _fmt_values(total_bilirubin=total_bilirubin, direct_bilirubin=direct_bilirubin,
                                  indirect_bilirubin=indirect_bilirubin, alt=alt, ast=ast, alp=alp, ggt=ggt),
            "TriggeredValues": ", ".join(triggered),
            "PartialTriggered": ", ".join(partial_triggered)
        }]
evaluate_gilbert_syndrome_schema = {
    'type': 'function',
    'function': {
        'name': 'evaluate_gilbert_syndrome',
        'description': ('Evaluate Gilbert Syndrome susceptibility from the bilirubin split '
                        '(total, direct, indirect) and liver enzymes (ALT, AST, ALP, GGT), '
                        'plus clinical history. Blood-only - no genetics dependency.'),
        'parameters': {
            'type': 'object',
            'properties': {
                'total_bilirubin': {
                    'type': ['number', 'null'],
                    'description': 'total_bilirubin, mg/dL. Null if not tested.',
                },
                'direct_bilirubin': {
                    'type': ['number', 'null'],
                    'description': 'direct_bilirubin, mg/dL. Null if not tested.',
                },
                'indirect_bilirubin': {
                    'type': ['number', 'null'],
                    'description': 'indirect_bilirubin, mg/dL. Null if not tested (derived from total minus direct when both are given).',
                },
                'alt': {
                    'type': ['number', 'null'],
                    'description': 'alt (SGPT), U/L. Null if not tested.',
                },
                'ast': {
                    'type': ['number', 'null'],
                    'description': 'ast (SGOT), U/L. Null if not tested.',
                },
                'alp': {
                    'type': ['number', 'null'],
                    'description': 'alp, U/L. Null if not tested.',
                },
                'ggt': {
                    'type': ['number', 'null'],
                    'description': 'ggt, U/L. Null if not tested.',
                },
                'family_history': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Gilbert Syndrome', {}).get('family_history', []),
                    },
                    'description': 'Which of these the patient reports in family history.',
                },
                'past_history': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Gilbert Syndrome', {}).get('past_history', []),
                    },
                    'description': "Which of these are in the patient's own past medical history.",
                },
                'symptoms': {
                    'type': 'array',
                    'items': {
                        'type': 'string',
                        'enum': USER_CONTEXT.get('Gilbert Syndrome', {}).get('symptoms', []),
                    },
                    'description': 'Which of these symptoms the patient reports.',
                },
            },
            'required': ['total_bilirubin', 'direct_bilirubin', 'indirect_bilirubin',
                         'alt', 'ast', 'alp', 'ggt',
                         'family_history', 'past_history', 'symptoms'],
            'additionalProperties': False,
        },
        'strict': True,
    },
}
# Apply with_enrichment to every live evaluate_* in one place - the single
# choke point that guarantees Domain/Blood Marker(s)/All Blood Marker(s)/
# Snapshot Category are always present on every evaluate_*'s own return
# value, without touching any of the 13 functions' bodies above. Add a new
# condition's function name here when it's enabled.
for _evaluator_name in [
    "evaluate_type2_diabetes", "evaluate_maturity_onset_diabetes_of_the_young", "evaluate_hypothyroidism",
    "evaluate_hyperthyroidism", "evaluate_coronary_artery_disease", "evaluate_asthma",
    "evaluate_allergic_rhinitis", "evaluate_nafld", "evaluate_inflammatory_bowel_disease",
    "evaluate_hereditary_hemochromatosis", "evaluate_eczema", "evaluate_atopic_dermatitis",
    "evaluate_prostate_risk","evaluate_Celiac_disease","evaluate_gilbert_syndrome"
]:
    globals()[_evaluator_name] = with_enrichment(globals()[_evaluator_name])
del _evaluator_name


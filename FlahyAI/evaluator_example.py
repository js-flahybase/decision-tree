# This is an example of structure of an evaluator function along with its schema.
# All connected dependencies and their working are available in *_AI.py files.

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
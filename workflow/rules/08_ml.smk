# workflow/rules/08_ml.smk
"""
Baseline ML model using MLTrainer class.
"""
import sys, os
sys.path.insert(0, os.getcwd())
import pandas as pd

rule baseline_model_ecor72:
    input:
        features = config["feature_table"]["output"],
        metadata = config["metadata"]
    output:
        metrics = "results/ml/ecor72/baseline_metrics.json",
        model = "results/ml/ecor72/logreg_model.pkl"
    params:
        antibiotic = "trimethoprim/sulfamethoxazole",   # configurable
        phenotype_col = "Resistant Phenotype",
        random_seed = 42,
        cv_folds = 5
    script:
        "../scripts/MLTrainer.py"

rule ml_ecor72:
    input:
        "results/ml/ecor72/logreg_model.pkl"
    output:
        touch("results/ml/ecor72/baseline.done")
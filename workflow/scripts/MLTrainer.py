#!/usr/bin/env python
# workflow/scripts/MLTrainer.py
"""Train and evaluate baseline ML models for AMR prediction."""
import sys, os
sys.path.insert(0, os.getcwd())
import pandas as pd
import numpy as np
import json
import joblib
import logging
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import cross_val_predict, StratifiedKFold
from sklearn.metrics import f1_score, accuracy_score, classification_report
import snakemake

class MLTrainer:
    """Baseline classifier using genomic features."""
    
    def __init__(self, feature_table_path, metadata_path, 
                 antibiotic, phenotype_col="Resistant Phenotype",
                 random_seed=42, cv_folds=5):
        self.feature_path = feature_table_path
        self.metadata_path = metadata_path
        self.antibiotic = antibiotic
        self.phenotype_col = phenotype_col
        self.random_seed = random_seed
        self.cv_folds = cv_folds
        self.logger = logging.getLogger(__name__)
    
    def load_data(self):
        """Load features and merge with phenotype labels."""
        # Load feature matrix
        X = pd.read_parquet(self.feature_path)
        X.index = X.index.astype(str)
        
        # Load phenotype labels
        meta = pd.read_parquet(
            self.metadata_path,
            columns=["Genome ID", "Antibiotic", self.phenotype_col]
        )
        meta = meta[meta["Antibiotic"] == self.antibiotic]
        meta = meta.drop_duplicates(subset=["Genome ID", self.phenotype_col])
        meta = meta.set_index("Genome ID")[self.phenotype_col]
        meta.index = meta.index.astype(str)
        
        # Align
        common = X.index.intersection(meta.index)
        if len(common) == 0:
            raise ValueError("No overlapping samples between features and phenotype!")
        
        X = X.loc[common]
        y = meta.loc[common]
        
        # Keep only S and R, drop I/Unknown
        mask = y.isin(["Susceptible", "Resistant"])
        X = X[mask]
        y = y[mask].map({"Susceptible": 0, "Resistant": 1})
        
        self.logger.info("Loaded %d samples with %d features", len(y), X.shape[1])
        return X, y
    
    def train_and_evaluate(self, X, y):
        """Cross‑validated evaluation and final model training."""
        model = LogisticRegression(
            max_iter=1000,
            class_weight="balanced",
            random_state=self.random_seed
        )
        
        cv = StratifiedKFold(
            n_splits=self.cv_folds,
            shuffle=True,
            random_state=self.random_seed
        )
        
        # Cross‑validated predictions
        y_pred = cross_val_predict(model, X, y, cv=cv, method='predict')
        
        # Metrics
        f1 = f1_score(y, y_pred, pos_label=1)
        acc = accuracy_score(y, y_pred)
        report = classification_report(y, y_pred, output_dict=True)
        
        # Retrain on full data
        model.fit(X, y)
        
        metrics = {
            "antibiotic": self.antibiotic,
            "n_samples": int(len(y)),
            "n_features": int(X.shape[1]),
            "f1_score": f1,
            "accuracy": acc,
            "classification_report": report,
            "cv_folds": self.cv_folds,
            "model_type": "LogisticRegression"
        }
        return model, metrics
    
    def run(self, model_output, metrics_output):
        """Full pipeline: load, train, evaluate, save."""
        X, y = self.load_data()
        if len(y) < 10:
            raise ValueError(f"Only {len(y)} samples, cannot train.")
        
        model, metrics = self.train_and_evaluate(X, y)
        
        joblib.dump(model, model_output)
        with open(metrics_output, "w") as f:
            json.dump(metrics, f, indent=2)
        
        self.logger.info("Model saved to %s", model_output)
        self.logger.info("F1 = %.4f, Accuracy = %.4f", 
                        metrics["f1_score"], metrics["accuracy"])

if __name__ == "__main__":
    trainer = MLTrainer(
        feature_table_path=snakemake.input.features,
        metadata_path=snakemake.input.metadata,
        antibiotic=snakemake.params.antibiotic,
        phenotype_col=snakemake.params.phenotype_col,
        random_seed=snakemake.params.random_seed,
        cv_folds=snakemake.params.get("cv_folds", 5)
    )
    trainer.run(
        model_output=snakemake.output.model,
        metrics_output=snakemake.output.metrics
    )
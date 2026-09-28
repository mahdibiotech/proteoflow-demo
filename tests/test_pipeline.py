import shutil
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from proteoflow import impute, io, pipeline, stats
from proteoflow.synth import make_synthetic


class TestImport(unittest.TestCase):
    def test_diann_filters_and_dedups(self):
        d = tempfile.mkdtemp()
        df = pd.DataFrame({
            "Run": ["r1"] * 4 + ["r2"] * 2, "Protein.Group": ["P1", "P1", "P2", "P3", "P1", "P2"],
            "Genes": ["G1", "G1", "G2", "G3", "G1", "G2"],
            "Q.Value": [0.001, 0.002, 0.001, 0.05, 0.001, 0.001],   # ligne P3 hors seuil
            "PG.Q.Value": [0.001] * 6, "PG.MaxLFQ": [100, 100, 200, 300, 110, 0]})  # P2/r2 = 0 -> NaN
        p = Path(d) / "report.tsv"
        df.to_csv(p, sep="\t", index=False)
        mat, ann = io.read_diann_report(p)
        self.assertEqual(set(mat.index), {"P1", "P2"})                 # P3 filtré
        self.assertEqual(mat.loc["P1", "r1"], 100)                      # dédoublonné
        self.assertTrue(np.isnan(mat.loc["P2", "r2"]))                  # 0 -> manquant
        self.assertEqual(ann.loc["P1", "gene"], "G1")

    def test_missing_columns_raise(self):
        d = tempfile.mkdtemp()
        p = Path(d) / "bad.tsv"
        pd.DataFrame({"Run": ["a"]}).to_csv(p, sep="\t", index=False)
        with self.assertRaises(ValueError):
            io.read_diann_report(p)


class TestImputeStats(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(0)
        cols = [f"{c}_{i}" for c in ("A", "B") for i in range(4)]
        self.groups = pd.Series(["A"] * 4 + ["B"] * 4, index=cols)
        x = rng.normal(20, 0.2, (200, 8))
        x[:20, 4:] += 2.0                                     # 20 protéines +2 log2 dans B
        self.df = pd.DataFrame(x, index=[f"P{i}" for i in range(200)], columns=cols)
        self.ann = pd.DataFrame({"gene": [f"G{i}" for i in range(200)]}, index=self.df.index)

    def test_imputation_fills_all(self):
        holed = self.df.mask(np.random.default_rng(1).random(self.df.shape) < 0.1)
        for m in ("downshift", "knn", "sample_min"):
            out = impute.impute(holed, m, {})
            self.assertFalse(out.isna().any().any(), m)
            self.assertEqual(out.shape, holed.shape)

    def test_stats_recovers_planted(self):
        d = stats.anova_tukey(self.df, self.df, self.groups, self.ann, "A")["B_vs_A"]
        found = set(d.loc[d.significant, "protein"])
        self.assertTrue({f"P{i}" for i in range(20)} <= found)
        self.assertLessEqual(len(found - {f"P{i}" for i in range(20)}), 1)
        self.assertAlmostEqual(d.set_index("protein").loc["P0", "log2FC"], 2.0, delta=0.4)

    def test_needs_two_replicates(self):
        g = self.groups.copy()
        with self.assertRaises(ValueError):
            stats.anova_tukey(self.df[["A_0", "B_0", "B_1"]], self.df[["A_0", "B_0", "B_1"]], g[["A_0", "B_0", "B_1"]], self.ann, "A")


class TestReproducibility(unittest.TestCase):
    def test_same_hash_twice(self):
        d = Path(tempfile.mkdtemp())
        make_synthetic(d / "syn", n_prot=600, n_rep=4, seed=3)
        cfg = yaml.safe_load(open("config/params.yaml"))
        cfg["input"]["path"] = str(d / "syn/report.tsv")
        cfg["input"]["metadata"] = str(d / "syn/samples.tsv")
        cfg["enrichment"]["gmt"] = str(d / "syn/genesets.gmt")
        hashes = []
        for k in range(2):
            cfg["output_dir"] = str(d / f"out{k}")
            cp = d / f"cfg{k}.yaml"
            cp.write_text(yaml.safe_dump(cfg))
            hashes.append(pipeline.run(str(cp))["results_hash"])
        shutil.rmtree(d)
        self.assertEqual(hashes[0], hashes[1])


if __name__ == "__main__":
    unittest.main()

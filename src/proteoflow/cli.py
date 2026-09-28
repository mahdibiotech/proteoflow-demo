import argparse

from .pipeline import run
from .synth import make_synthetic


def main():
    ap = argparse.ArgumentParser(prog="proteoflow", description="Pipeline protéomique DIA reproductible")
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="Exécuter le pipeline complet")
    r.add_argument("--config", required=True)
    s = sub.add_parser("synth", help="Générer un jeu de données synthétique")
    s.add_argument("--out", default="data/synthetic")
    a = ap.parse_args()
    if a.cmd == "run":
        res = run(a.config)
        print(f"Rapport : {res['out'] / 'report.html'}")
        print(f"Empreinte des résultats : {res['results_hash']}")
    else:
        print(f"Données synthétiques écrites dans {make_synthetic(a.out)}")


if __name__ == "__main__":
    main()

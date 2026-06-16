"""
Version ligne de commande (sans interface).

Exemples :
    python cli.py vato 2
    python cli.py vato 2 --alphabet abdefghijklmnoprstvyz
    python cli.py vato 1 --compte    (affiche seulement le nombre)
"""

import argparse

from core import levenshtein


def main() -> None:
    p = argparse.ArgumentParser(description="Mots à distance de Levenshtein <= k de M.")
    p.add_argument("mot", help="mot de référence M")
    p.add_argument("k", type=int, help="seuil de distance")
    p.add_argument("--alphabet", default=levenshtein.ALPHABET_MALGACHE)
    p.add_argument("--compte", action="store_true", help="afficher seulement le total")
    args = p.parse_args()

    resultat = levenshtein.enumerer_liste(args.mot.lower(), args.k, args.alphabet)

    if args.compte:
        print(len(resultat))
        return

    for mot, dist in resultat:
        print(f"{dist}\t{mot}")
    print(f"\n{len(resultat)} mots à distance <= {args.k} de « {args.mot} ».")


if __name__ == "__main__":
    main()

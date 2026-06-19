"""
Tests unitaires du cœur algorithmique (lancer : `pytest` à la racine).

Couvre les invariants importants de chaque lot, dont la propriété clé du Filtre
de Bloom (aucun faux négatif) et la reconstruction de la séquence cible.
"""

import io
import sys
from pathlib import Path

RACINE = Path(__file__).resolve().parents[1]
if str(RACINE) not in sys.path:
    sys.path.insert(0, str(RACINE))

from core import alignment, assembler, io_fastq, kmers  # noqa: E402
from core.bloom import FiltreDeBloom  # noqa: E402


# --------------------------------------------------------------------------- #
# Lot 1 — ingestion / qualité / k-mers
# --------------------------------------------------------------------------- #
def test_parser_fastq():
    contenu = "@r1\nACGT\n+\nIIII\n@r2\nTTGG\n+\n!!!!\n"
    reads = list(io_fastq.parser_fastq(io.StringIO(contenu)))
    assert len(reads) == 2
    assert reads[0].identifiant == "r1"
    assert reads[0].sequence == "ACGT"
    # 'I' = ord 73 -> Q40 ; '!' = ord 33 -> Q0
    assert reads[0].qualites == [40, 40, 40, 40]
    assert reads[1].qualites == [0, 0, 0, 0]


def test_filtre_qualite():
    contenu = "@bon\nACGT\n+\nIIII\n@mauvais\nACGT\n+\n!!!!\n"
    reads = list(io_fastq.parser_fastq(io.StringIO(contenu)))
    gardes = io_fastq.filtrer_par_qualite(reads, seuil_qualite=20)
    assert [r.identifiant for r in gardes] == ["bon"]


def test_decoupage_kmers():
    assert list(kmers.decouper_en_kmers("ACGTA", 3)) == ["ACG", "CGT", "GTA"]


def test_spectre_et_histogramme():
    spectre = kmers.compter_kmers(["ACGTACGT"], k=3)
    # "ACG" et "CGT" apparaissent 2 fois, les autres 1 fois.
    assert spectre["ACG"] == 2
    assert spectre["CGT"] == 2
    hist = kmers.histogramme_frequences(spectre)
    assert hist[2] == 2  # deux k-mers distincts vus 2 fois


# --------------------------------------------------------------------------- #
# Lot 2 — alignement (LCS)
# --------------------------------------------------------------------------- #
def test_lcs_basique():
    res = alignment.aligner_lcs("AGCAT", "GAC")
    assert res.longueur_lcs == 2  # "GA" ou "AC" selon le backtrack
    assert res.sous_sequence in {"GA", "AC"}


def test_lcs_identique():
    res = alignment.aligner_lcs("ACGTACGT", "ACGTACGT")
    assert res.longueur_lcs == 8
    assert res.score_identite == 1.0
    assert res.position_chevauchement == (0, 0)


def test_rendu_lisible_ne_plante_pas():
    res = alignment.aligner_lcs("ACGT", "AGT")
    rendu = alignment.rendu_lisible("ACGT", "AGT", res)
    assert rendu.count("\n") == 2  # trois lignes


# --------------------------------------------------------------------------- #
# Lot 3 — Filtre de Bloom
# --------------------------------------------------------------------------- #
def test_bloom_aucun_faux_negatif():
    """Propriété fondamentale : tout élément inséré DOIT tester positif."""
    f = FiltreDeBloom.depuis_capacite(1000, p_cible=0.01)
    elements = [f"kmer_{i}" for i in range(1000)]
    f.inserer_plusieurs(elements)
    assert all(e in f for e in elements)  # zéro faux négatif


def test_bloom_faux_positifs_bornes():
    """Le taux de faux positifs observé reste proche de la cible."""
    f = FiltreDeBloom.depuis_capacite(1000, p_cible=0.01)
    f.inserer_plusieurs(f"present_{i}" for i in range(1000))
    absents = [f"absent_{i}" for i in range(5000)]
    faux_positifs = sum(1 for e in absents if e in f)
    taux = faux_positifs / len(absents)
    assert taux < 0.05  # large marge au-dessus de la cible 1 %


# --------------------------------------------------------------------------- #
# Lot 3 — assemblage (reconstruction)
# --------------------------------------------------------------------------- #
def test_assemblage_reconstruit_sequence_simple():
    """Sans erreur, l'assemblage doit reconstruire la référence (recette > 98 %)."""
    from data.make_toy import REFERENCE as ref

    k = 21
    # Reads chevauchants couvrant toute la référence (pas d'erreur introduite ici).
    reads = [ref[i : i + 30] for i in range(0, len(ref) - 30 + 1)]
    res = assembler.assembler(reads, k=k, seuil_solidite=1, p_faux_positifs=1e-4)
    plus_long = res.contig_le_plus_long
    assert plus_long is not None
    # La référence doit être intégralement contenue dans le contig reconstruit.
    assert ref in plus_long.sequence
    assert assembler.identite(ref, plus_long.sequence) >= 98.0


def test_assemblage_toy_dataset_bruite_clause_de_recette():
    """
    Clause de recette du cahier des charges : à partir du vrai Toy Dataset
    (10 000 reads, 1 % d'erreur, tel que généré par data/make_toy.py), le
    contig le plus long doit reconstruire la référence avec une identité > 98 %.

    On régénère le dataset en mémoire (mêmes paramètres et graine que le
    script) plutôt que de dépendre du fichier data/toy_dataset.fastq sur
    disque, pour que le test reste déterministe et autonome.
    """
    from data.make_toy import REFERENCE as ref
    from data.make_toy import generer

    lignes = generer(ref, nb_reads=10_000, longueur_read=60, taux_erreur=0.01, graine=42)
    contenu = "\n".join(lignes) + "\n"
    reads = list(io_fastq.parser_fastq(io.StringIO(contenu)))
    sequences = [r.sequence for r in reads]

    res = assembler.assembler(sequences, k=21, seuil_solidite=11, p_faux_positifs=1e-4)
    plus_long = res.contig_le_plus_long
    assert plus_long is not None
    assert assembler.identite(ref, plus_long.sequence) >= 98.0

"""
Projet ASG-2026 — Pipeline d'assemblage "De Novo".

Le package `core` regroupe la logique algorithmique pure (sans dépendance à
l'interface). Chaque module correspond à un lot du cahier des charges :

- io_fastq  : Lot 1 — ingestion FASTQ, scores de qualité, conversion FASTA
- kmers     : Lot 1 — découpage en k-mers + histogramme de fréquence
- alignment : Lot 2 — alignement par programmation dynamique (LCS)
- bloom     : Lot 3 — Filtre de Bloom (structure oracle)
- assembler : Lot 3 — traversée "on-the-fly" du graphe de de Bruijn implicite
"""

__version__ = "1.0.0"

# Rapport Technique — ASG-2026

Pipeline d'assemblage *de novo*. Ce document justifie les choix algorithmiques
des trois lots du cahier des charges et présente l'analyse critique demandée
sur l'impact des faux positifs du Filtre de Bloom. Les chiffres ci-dessous
sont mesurés directement sur le code de `core/` (reproductibles via les
commandes indiquées), sur le Toy Dataset réel généré par `data/make_toy.py`
(référence de 400 pb, 10 000 reads de 60 pb, 1 % d'erreur, graine 42).

## 1. Score de similarité choisi (Lot 2)

L'alignement utilise la **Plus Longue Sous-Séquence Commune (LCS)** plutôt
qu'une distance d'édition (Levenshtein) ou un alignement type Needleman-Wunsch
avec matrice de score :

- La LCS autorise des "trous" sans les pénaliser explicitement — adaptée à
  des reads avec ~1 % d'erreurs où l'on cherche surtout *où* les deux reads se
  recouvrent, pas un score de substitution fin.
- Le **score d'identité** retenu est `longueur_LCS / min(len(A), len(B))`
  (`core/alignment.py:ResultatAlignement.score_identite`) : normalisé par le
  plus court des deux reads, donc ∈ [0, 1] et comparable entre paires de reads
  de longueurs différentes.
- La **position du chevauchement** est le premier couple `(i, j)` de la LCS
  dans A et B (`position_chevauchement`) — c'est la donnée utile pour fusionner
  deux reads qui se recouvrent.

Limite assumée : la LCS ignore les insertions/délétions hors de la
sous-séquence commune et ne pénalise pas les positions ; elle est donc plus
adaptée à une validation locale "rapide" qu'à un alignement biologique de
référence (BLAST, Smith-Waterman avec matrice de substitution). C'est
cohérent avec le rôle du Lot 2 dans le cahier des charges : "valider
localement certains chevauchements complexes", pas remplacer l'assemblage.

## 2. Impact de la taille de k sur la résolution du graphe (Lot 3)

Mesuré sur le Toy Dataset bruité (seuil de solidité = 11, filtre strict
`p = 1e-4`) :

| k  | k-mers solides | nb contigs | contig le plus long | identité vs référence (400 pb) |
|----|-----------------|------------|----------------------|-------------------------------|
| 11 | 424             | 16         | 311 pb               | 77.75 %                       |
| 15 | 396             | 6          | 338 pb               | 84.50 %                       |
| 18 | 390             | 5          | 338 pb               | 84.50 %                       |
| **21** | **381**     | **2**      | **400 pb**           | **100.00 %**                  |
| 25 | 376             | 1          | 400 pb               | 100.00 %                      |
| 31 | 370             | 1          | 400 pb               | 100.00 %                      |

Observations :

- **k trop petit (≤ 18)** : un même k-mer court a davantage de chances de se
  répéter dans la référence (même non répétitive à l'échelle des k-mers
  longs) — le graphe de de Bruijn implicite devient enchevêtré, le nombre de
  bifurcations augmente, et la traversée s'arrête prématurément en de
  nombreux contigs courts (16 contigs pour k=11 contre 1-2 pour k≥21).
- **k au voisinage de 21-25** : sur ce dataset, c'est le point où le graphe
  devient linéaire (couverture suffisante, k-mers tous distincts) → un seul
  contig de 400 pb, identité 100 %. C'est la zone qui satisfait la clause de
  recette (> 98 %).
- **k trop grand** : non observé en dégradation ici (référence non répétitive
  et reads de 60 pb encore assez longs pour k=31), mais le compromis attendu
  en théorie est une perte de couverture : moins de reads contiennent un
  k-mer entier de longueur k, donc moins de k-mers solides et un risque de
  fragmentation par sous-couverture sur des données réelles plus bruitées ou
  des reads plus courts.

Reproductible via la page **Assemblage** (k en saisie libre depuis cette
version) ou via `pytest tests/test_core.py -k toy_dataset`.

## 3. Analyse critique des faux positifs du Filtre de Bloom (Lot 3)

Le Filtre de Bloom n'a **pas de faux négatif** (propriété testée dans
`tests/test_core.py::test_bloom_aucun_faux_negatif`) mais peut répondre "oui"
à un k-mer jamais inséré — un **chemin fantôme** : la traversée *on-the-fly*
suit alors une extension qui n'existe pas réellement dans les reads,
produisant un contig erroné ou une bifurcation artificielle.

Mesuré sur le même dataset (k=21, seuil=11, 381 k-mers solides) en faisant
varier le dimensionnement du filtre — désormais réglable manuellement dans la
page **Assemblage** (case "Régler manuellement m et k") :

| Filtre                          | m (bits) | k (hachages) | taux de remplissage | faux positifs estimés | contigs | identité |
|----------------------------------|---------:|-------------:|---------------------:|------------------------:|--------:|---------:|
| Strict (`p` cible = 1e-4)        | 7 304    | 13           | 49.3 %                | 0.010 %                | 2       | 100.0 %  |
| Lâche (`p` cible = 1e-2)          | 3 652    | 7            | 51.6 %                | 0.98 %                 | 15      | 21.5 %   |
| Dégradé volontairement (m=200, k=2) | 200   | 2            | 97.0 %                | 94.1 %                 | 381     | 5.25 %   |

Lecture :

- Avec un filtre **sous-dimensionné** (peu de bits par élément), le taux de
  remplissage grimpe et le taux de faux positifs explose — chaque k-mer
  inexistant a une forte probabilité de "tester positif". La traversée
  rencontre alors des bifurcations fantômes partout, s'arrête presque
  immédiatement, et le nombre de contigs explose (381 contigs d'environ un
  k-mer chacun, identité quasi nulle).
- Avec un filtre **correctement dimensionné** (`m`/`n` ≈ 19 bits par élément
  pour `p = 1e-4` ici), le taux de faux positifs réel mesuré (0.01 %) est
  cohérent avec la cible, et le graphe implicite reste fidèle au graphe réel
  → reconstruction complète.
- Conclusion pratique : **`m` doit être choisi en fonction du nombre de
  k-mers solides attendu**, pas d'une taille fixe. C'est pourquoi
  `FiltreDeBloom.depuis_capacite(n, p)` (formule `m = -(n·ln p)/(ln 2)²`)
  est le mode par défaut de l'application ; le réglage manuel n'est utile que
  pour cette démonstration pédagogique de la dégradation.
- Un `seuil_solidite` trop bas a un effet aggravant : il augmente `n` (plus de
  k-mers, y compris ceux issus d'erreurs de séquençage) sans agrandir `m`, ce
  qui regonfle artificiellement le taux de remplissage et donc les faux
  positifs — d'où l'intérêt de l'histogramme de fréquence du Lot 1 pour choisir
  un seuil qui exclut les k-mers d'erreur avant l'étape Bloom.

## 4. Scalabilité : Filtre de Bloom vs dictionnaire standard

Mesure réelle (`sys.getsizeof`, fonction `core.bloom.comparer_a_dictionnaire`,
affichée dans la page Assemblage) pour les 381 k-mers solides (k=21,
filtre strict) :

| Structure                  | Mémoire mesurée |
|-----------------------------|-----------------:|
| `set` Python (381 k-mers)   | 55.28 Ko         |
| Filtre de Bloom (m=7304 bits)| 0.89 Ko         |
| **Facteur de gain**         | **×62**          |

Le `set`/`dict` Python doit allouer un objet `str` séparé par k-mer (en-tête
d'objet + buffer de caractères, de l'ordre de 70-90 octets pour un k-mer de 21
caractères en Python 3) **en plus** de sa table de hachage interne — la
mémoire croît donc en **O(n·(k + constante d'objet))**.

Le Filtre de Bloom occupe toujours exactement **m bits**, choisis une fois
pour `n` éléments et un taux de faux positifs cible `p`, **indépendamment de
la longueur des k-mers** (`m_bits` ne dépend pas de `k` dans la formule de
dimensionnement). À l'échelle du laboratoire (génome viral, des millions de
reads, des dizaines de millions de k-mers distincts), ce facteur de gain
mémoire — déjà ×62 sur ce petit jeu de 381 éléments — devient déterminant : un
`dict` de k-mers pour un génome bactérien (k=31, ~5.10⁶ k-mers distincts)
pèserait plusieurs centaines de Mo, contre quelques Mo pour un Bloom filter
dimensionné à `p = 1e-4` (`m ≈ 19 bits/élément`, soit ~12 Mo pour 5.10⁶
éléments). C'est ce compromis (mémoire constante contre un taux de faux
positifs non nul et maîtrisable) qui justifie le choix du Filtre de Bloom
plutôt que d'un dictionnaire pour matérialiser le graphe de de Bruijn
implicite — exactement l'approche Minia 2 visée par le cahier des charges.

## 5. Validation de la clause de recette

`tests/test_core.py::test_assemblage_toy_dataset_bruite_clause_de_recette`
régénère en mémoire le Toy Dataset réel (10 000 reads, 60 pb, 1 % d'erreur,
graine 42 — identique à `python data/make_toy.py`) et vérifie que
l'assemblage (k=21, seuil de solidité=11, filtre strict) atteint une identité
≥ 98 % avec la référence. Résultat mesuré : **100.0 %** (2 contigs, le plus
long couvrant exactement les 400 pb de la référence). La clause de recette du
cahier des charges est donc satisfaite et vérifiée automatiquement (`pytest`),
pas seulement constatée manuellement dans l'interface.

# Analyse de Complexité — ASG-2026

Note de calcul comparant la complexité spatiale et temporelle de l'alignement
par programmation dynamique (Lot 2, O(n²)) face à l'approche par graphe de de
Bruijn implicite (Lot 3). Notations : `R` = nombre de reads, `L` = longueur
moyenne d'un read, `k` = taille des k-mers, `G` = taille du génome/contig
visé, `N` = nombre de k-mers distincts solides.

## 1. Alignement par programmation dynamique (Lot 2)

`core/alignment.py:_construire_matrice` remplit une matrice `(n+1)×(m+1)` où
`n = len(A)`, `m = len(B)` :

- **Temps** : O(n·m) — une cellule par paire de positions, calcul O(1) par
  cellule. Avec `n ≈ m ≈ L`, c'est **O(L²)**.
- **Espace** : O(n·m) = **O(L²)** — la matrice complète est conservée pour le
  backtracking (reconstruction de la LCS et rendu lisible, exigés par le
  cahier des charges). Une variante "score seul" pourrait descendre à O(L) en
  espace (deux lignes de la matrice), mais ne permettrait plus l'affichage de
  l'alignement.

Mesure empirique (`core/alignment.py:aligner_lcs`, séquences aléatoires de
longueur `n`, machine de développement) :

| n   | temps mesuré |
|-----|-------------:|
| 60  | 0.0007 s     |
| 120 | 0.0026 s     |
| 240 | 0.0104 s     |
| 480 | 0.0522 s     |
| 960 | 0.2460 s     |

Chaque doublement de `n` multiplie le temps par **~4** — conforme à O(n²)
(`4 = 2²`).

**Pour comparer R reads deux à deux** (ce que l'alignement global devrait
faire pour assembler par chevauchements), il faudrait `O(R²)` paires, chacune
en `O(L²)` : complexité totale **O(R²·L²)**, à la fois en temps et — si on
voulait garder toutes les matrices — en espace. C'est précisément le coût que
le cahier des charges qualifie de "trop coûteux en ressources" pour des
millions de reads (R = 10⁶ ⇒ R² = 10¹²).

## 2. Approche par graphe de de Bruijn implicite (Lot 3)

### 2.1 Construction du spectre de k-mers et du Filtre de Bloom

- Découpage en k-mers (`core/kmers.py:compter_kmers`) : chaque read de
  longueur `L` produit `L-k+1` k-mers ⇒ **O(R·L)** au total, temps et espace
  (le `Counter` intermédiaire contient au plus `R·(L-k+1)` entrées avant
  filtrage par solidité).
- Insertion des `N` k-mers solides dans le Filtre de Bloom
  (`core/bloom.py:inserer`) : chaque insertion calcule `k_hachages` positions
  en **O(k_hachages)** (constant, indépendant de `N`) ⇒ **O(N)** au total en
  temps.
- **Espace du filtre : O(m) bits**, où `m` est fixé une fois pour `N` et un
  taux de faux positifs cible `p` (`m = -(N·ln p)/(ln 2)²`) — **indépendant de
  la longueur des k-mers et borné même si `N` est sous-estimé** (seul le taux
  de faux positifs se dégrade, la mémoire ne croît pas dynamiquement). C'est
  la propriété centrale qui motive l'approche Minia 2 : le graphe de de
  Bruijn (qui aurait `N` nœuds et jusqu'à `4N` arêtes stockés explicitement,
  soit `O(N·k)` en représentation naïve) n'est **jamais matérialisé**.

### 2.2 Traversée *on-the-fly*

Pour chaque seed, `_etendre_avant`/`_etendre_arriere` (`core/assembler.py`)
génèrent 4 candidats et testent chacun en `O(k_hachages)` contre le filtre,
puis avancent d'une base :

- **Temps par contig** : `O(longueur_contig · k_hachages)` ≈ **O(L_contig)**
  (le nombre de hachages `k_hachages` est une petite constante, typiquement
  3-15 ici). Sur l'ensemble des `N` seeds, la traversée totale est bornée par
  **O(N)** une fois les nœuds déjà visités exclus (chaque k-mer n'est étendu
  depuis qu'une fois grâce à l'ensemble `visites`).
- **Espace** : le tableau de bits du filtre (`O(m)`, déjà compté) **plus**
  l'ensemble `visites: Set[str]` qui mémorise chaque k-mer déjà parcouru pour
  éviter les boucles infinies. Ce second ensemble coûte **O(N·k)** en mémoire
  (un `set` Python de chaînes, comme analysé dans le Rapport Technique §4) —
  c'est une nuance importante : la mémoire totale du moteur d'assemblage
  n'est pas purement O(m), elle reste dominée par O(m) tant que `N·k ≪`
  mémoire d'un dictionnaire complet de tous les k-mers *en doublons* (reads
  bruts), mais ce n'est pas un O(1) absolu. Une implémentation plus proche de
  Minia réelle remplacerait ce `set` par une seconde structure compacte
  (ex. un second Bloom filter "k-mers visités", au prix d'un risque de
  cycles/branches manqués) — compromis documenté ici plutôt que masqué.

### 2.3 Bilan

| Étape                          | Temps              | Espace                          |
|--------------------------------|---------------------|----------------------------------|
| Découpage k-mers + spectre     | O(R·L)               | O(R·L) (transitoire, avant filtrage) |
| Insertion Bloom                | O(N · k_hachages) ≈ O(N) | O(m) bits, fixe                |
| Traversée on-the-fly           | O(N · k_hachages) ≈ O(N) | O(m) + O(N·k) (ensemble `visites`) |
| **Total assemblage (Lot 3)**   | **O(R·L)**           | **O(R·L) transitoire, puis O(m + N·k)** |

## 3. Comparaison directe

Pour reconstruire un génome à partir de `R` reads de longueur `L` :

| Approche                          | Temps              | Espace                  |
|------------------------------------|---------------------|--------------------------|
| Alignement global deux-à-deux (O(n²)) | **O(R²·L²)**     | O(R²·L²) si tout est gardé, sinon O(L²) par paire |
| Graphe de de Bruijn implicite (Bloom) | **O(R·L)**       | **O(m) + O(N·k)**, avec `m`, `N` indépendants de `R²` |

Sur le Toy Dataset (R = 10 000, L = 60) : l'alignement deux-à-deux
représenterait jusqu'à `R²/2 ≈ 5.10⁷` paires de reads, chacune en O(L²) =
3 600 opérations — de l'ordre de **1.8·10¹¹ opérations**. L'assemblage par
graphe traite le même jeu de données en **O(R·L) = 6·10⁵ opérations** pour le
comptage de k-mers, plus O(N) ≈ quelques centaines d'extensions pour la
traversée — mesuré en pratique à moins d'une seconde (cf. Rapport Technique
§5). Le gain n'est pas une constante : il croît avec `R`, ce qui est
exactement le problème de scalabilité posé par le cahier des charges
("millions de reads").

## 4. Conclusion

L'alignement par programmation dynamique (Lot 2) reste pertinent **localement**
— valider un chevauchement entre deux reads précis, avec un score exact et un
rendu lisible — mais sa complexité quadratique en interdit l'usage *global*
sur l'ensemble des reads. L'approche par graphe de de Bruijn implicite (Lot 3)
ramène le problème à une passe quasi-linéaire en `R·L` en acceptant un risque
contrôlé de faux positifs (cf. Rapport Technique §3), ce qui est le compromis
fondamental de l'approche Minia 2 : échanger de l'exactitude marginale contre
une complexité spatiale bornée par `m`, indépendante du nombre de reads.

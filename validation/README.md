# Validation des scripts du rapport final

Un jeu de données synthétique dont les réponses sont connues, puis les **scripts de production
eux-mêmes** tournent dessus et on compare l'observé à l'attendu. Rien de l'analyse réelle n'est lu
ni écrit : le jeu est construit de zéro.

Emplacement : `~/claude-science/results/exact_reference/validation_tests/`

## Contenu

| Fichier | Rôle |
|---|---|
| `make_test_data.py` | Construit le jeu de test au format d'entrée exact des scripts : 9 couples écrits à la main pour les distances, puis 400 génomes pour les rangs et les classes. |
| `check_reference.py` | Compare la sortie de `contig_reference_exact_60k.R` aux attendus, recalculés ici à partir des coordonnées. |
| `check_glmm.py` | Compare les odds ratios de `blast_glmm_rank_paper_60k.R` à ceux que chaque classe a été simulée avec. |
| `cog_cmh.py` | Le test d'enrichissement des COG (Mantel-Haenszel stratifié par espèce, Benjamini-Hochberg), sorti de l'analyse pour être testable. |
| `test_cog_cmh.py` | Quinze contrôles de ce test sur des tables dont la réponse est connue. |
| `run_validation.sbatch` | Enchaîne tout sur le cluster, y compris la partie modèles qui demande glmmTMB. |

## Lancer

```bash
cd ~/claude-science/results/exact_reference/validation_tests
sbatch run_validation.sbatch          # tout, y compris les modèles
python3 test_cog_cmh.py               # les contrôles COG seuls, sans cluster
```

Le sbatch cherche lui-même un `python3` qui a numpy, pandas et scipy, et un `Rscript` qui a
glmmTMB, data.table et optparse ; `PYTHON=` et `RSCRIPT=` forcent le choix. Il écrit dans
`snakemake/tmp/validation_<job>` et ne touche à rien d'autre. Chaque étape affiche une ligne
`[PASS]` ou `[FAIL]` et le job s'arrête en erreur si un contrôle échoue.

## 1. Les distances

Neuf couples écrits à la main, avec la valeur attendue calculée à la main dans le fichier :

| Contig | Cas | Attendu |
|---|---|---|
| linéaire | MRG à droite | 12000 − 11000 = 1 000 |
| linéaire | MRG à gauche | 10000 − 6000 = 4 000 |
| linéaire | gènes qui se chevauchent | 0 |
| linéaire | gènes adjacents | 1 |
| circulaire | plus court dans l'autre sens | 100000 − 96000 + 10000 = 14 000 |
| circulaire | plus court en direct | 20000 − 11000 = 9 000 |
| circulaire | passage par l'origine | 100000 − 99000 + 2000 = 3 000 |
| **linéaire** | **les mêmes gènes, sans passage par l'origine** | **98000 − 3000 = 95 000** |
| circulaire | deux arcs presque égaux | 48 500 contre 49 500 |

Les deux dernières lignes sont le contraste qui compte : la même paire de gènes donne 3 kb sur un
réplicon fermé et 95 kb sur un contig linéaire.

## 2. Les rangs

400 génomes, un contig par copie d'ARG, 200 gènes par contig placés à distance croissante de l'ARG :
le rang d'un gène est donc sa position et aucun gène n'est ex æquo. Chaque couple est tiré dans une
zone choisie, avec la probabilité que la classe est censée avoir :

| Classe | Dans les 2 % | Sous la médiane hors 2 % | Au-delà de la médiane |
|---|---|---|---|
| `short_class` | 0,30 | 0,45 | 0,25 |
| `long_class` | 0,005 | 0,195 | 0,80 |

`check_reference.py` recalcule tout à partir des coordonnées — distance, médiane de référence,
nombre de gènes plus proches, ex æquo, rang moyen — et compare colonne par colonne. Il vérifie
aussi que la bande des 2 % contient bien les 4 gènes les plus proches sur ces contigs (p₀ = 0,0201),
celle des 5 % les 10 plus proches et celle des 10 % les 20 plus proches.

`check_glmm.py` vérifie ensuite que le modèle renvoie l'odds ratio de la part observée divisé par
l'odds sous H₀, que l'intervalle de confiance couvre la valeur simulée, que la direction est la
bonne (`short_class` plus proche, `long_class` plus loin) et que l'écart-type entre espèces est
proche de zéro, comme simulé.

## 3. L'enrichissement des COG

`cog_cmh.py` a d'abord été confronté aux chiffres du rapport : sur les 25 catégories COG au seuil
2 % et en fenêtre ±25 gènes, il redonne les mêmes odds ratios à 9·10⁻¹⁶ près. Les contrôles portent
donc bien sur la méthode qui a produit les résultats.

`test_cog_cmh.py` vérifie ensuite :

- qu'un odds ratio commun de 1, 2,5, 8 ou 0,3 est bien retrouvé ;
- que sous l'hypothèse nulle 5 % des tests tombent sous p = 0,05, et que la correction de
  continuité rend le test légèrement conservateur plutôt que permissif ;
- que sous l'hypothèse nulle la correction BH à 0,01 ne retient rien sur 2 000 tests ;
- qu'une table confondue par l'espèce donne 14,3 une fois mise en commun mais 1,00 une fois
  stratifiée, ce qui est la raison d'être de la stratification ;
- qu'avec une seule strate la statistique vaut le khi-deux corrigé de Yates multiplié par
  (n−1)/n, donc un peu plus conservatrice ;
- que le sens de l'odds ratio est le bon ;
- que la correction BH tient le taux de fausses découvertes sous 5 %.

## Un garde-fou trouvé en route

La première tentative de l'étape 4 s'est arrêtée sur `Error: p0 <= 0`. La cause n'est pas un
défaut : le génome des distances a des contigs de quatre à sept gènes, et les 2 % les plus proches
de si peu de gènes forment une bande vide. Le script refuse alors de continuer plutôt que de
produire une probabilité nulle sous H₀. Le seuil est n_ref < 24 à 2 %, < 9 à 5 % et < 4 à 10 %.

Sur les données réelles le plus petit contig porteur d'un couple a n_ref = 30, donc ce garde-fou
n'a jamais pu se déclencher : aucun couple n'est concerné à aucun des trois seuils. Les couples
écrits à la main sont désormais écartés de l'étape des modèles, par un second fichier
`pairs_rank.csv.gz` ; ils restent dans l'étape des distances, qui est la leur.

## Ce que l'étape des modèles a appris

Sur le jeu de test chaque copie d'ARG porte exactement un couple. L'effet aléatoire « copie
d'ARG » de M3 ne peut donc pas être distingué de l'observation elle-même : il est non
identifiable. Le script le voit, l'écart-type de la copie part à 47,7 et la règle de signalement
(SD > 5, ou hessienne non définie positive) classe l'ajustement comme inutilisable. C'est le
comportement attendu, et `check_glmm.py` le teste comme tel plutôt que d'exiger un odds ratio juste.

Sur les données réelles la situation est tout autre : 819 477 couples pour 76 427 copies, soit
10,7 couples par copie, et les M3 publiés ont des écarts-types de copie de 0,41 à 0,83, une
hessienne définie positive et aucun signalement. L'effet de copie y est donc bien identifiable.

De même, lorsque l'écart-type de la copie n'est pas nul, l'odds ratio de la copie typique est plus
petit que celui de la part mise en commun — 0,205 contre 0,254 pour `long_class` à la médiane. Ce
n'est pas un écart à corriger mais la distinction entre conditionnel et marginal, celle-là même que
le rapport discute. Le contrôle vérifie donc le sens et la position relative, pas l'égalité.

## Résultats du 16/12/2026

Les quatre étapes lancées sur le cluster (job 1621619) : **tous les contrôles passent**.
9 couples de distance sur 9, 4 000 couples de rang sur 4 000, aucune colonne en désaccord,
15 contrôles COG sur 15 et 17 contrôles de modèles sur 17.

Les deux classes reviennent avec l'odds ratio qu'elles ont été simulées avec : `short_class`
21,49 pour 21,60 attendu de sa part observée, intervalle 19,1–24,2 qui couvre les 20,89 simulés,
appelée « MRG closer » ; `long_class` 0,344 pour 0,344, intervalle 0,203–0,581 qui couvre les
0,245 simulés, appelée « MRG farther ». Au niveau global M1 et M2 donnent 9,04 pour 9,08 attendu,
avec un écart-type entre espèces de 0,12, proche du zéro simulé.

Quatre contrôles avaient d'abord échoué, tous dans mes attendus et aucun dans les scripts
d'analyse : l'exemple de confusion que j'avais écrit ne confondait rien ; j'attendais du test à une
seule strate qu'il soit identique au khi-deux de Yates alors qu'il en est le produit par (n−1)/n ;
et je comparais deux ajustements que le script marque lui-même comme inutilisables. Les attendus
ont été corrigés, et les deux derniers sont devenus des contrôles du signalement, ce qui vaut mieux
que ce qu'ils testaient avant.

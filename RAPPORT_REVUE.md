# Revue de code RustEvap : bugs et améliorations

Date : 11/12/2026. Revue faite sur le commit `2392ddc` (branche `main`, arbre propre).

## 0. Méthode et état général

| Vérification | Résultat |
|---|---|
| `cargo build --release --workspace` | OK |
| `cargo test --release --workspace` | **153 tests OK** (128 lib + 25 evap-wasm), aucun échec |
| `cargo clippy --workspace --all-targets` | 1 avertissement (`unnecessary_map_or`, `src/evap/air_dp.rs:711`) |
| Lecture | drivers CLI, `table.rs`, `opc.rs`, `geom.rs`, `driver.rs` (évap. et cond.), `run.rs`, `core.rs` (état global), API WASM (`api.rs`, `cond_api.rs`, `common.rs`), interface web (`web/js/*`), scripts de build, CI, README |
| Sondes à l'exécution | programme jetable lié à `rustevap` + `evap_wasm` (hors dépôt) : entrées extrêmes de l'API web, fichiers corrompus, mélanges zéotropes, variables d'environnement, CLI lancée hors de la racine |

Le moteur est soigné : le portage est fidèle, bien commenté et validé contre EVAP-COND. La plupart des problèmes ci-dessous sont **en périphérie du moteur** : validation des entrées, cohérence CLI/web, chemins de fichiers, options sans effet et documentation. Ce sont des bugs que les utilisateurs rencontrent, mais les tests de non-régression numériques ne les détectent pas.

---

## Suivi des corrections (12/12/2026)

Après correction : `cargo clippy --workspace --all-targets -- -D warnings` ne signale rien, et `cargo test --release --workspace` passe **171 tests** (135 lib + 29 evap-wasm + 7 tests d'intégration CLI dans `tests/cli.rs`). Les cas d'exemple donnent en CLI des résultats identiques à l'origine. Modes 3, 7 et 8 de l'API web : identiques sur 12 points de comparaison avec `2392ddc`.

| # | Statut | Ce qui a été fait |
|---|---|---|
| 1.1 | corrigé | Facteur commun `CoilGeometry::airflow_factor()` utilisé par le driver et l'API web : la case agit désormais dans le web. Loi T/P **non** introduite (aucune référence EVAP-COND pour la valider) : constante 0,9786 documentée. Condenseur : comportement EVAP-COND conservé et documenté (README, infobulle). |
| 1.2 | corrigé | `t_sat_in_c` = rosée à P_in partout (CLI et web). Nouveau champ `t_ref_in_c` = T(P_in, x_in), utilisé dans la ligne « Inlet and outlet temperatures » de SI.RES et BT.RES. Test R407C. |
| 1.3 | corrigé | `Table::superheated_vapor` : si le flash TP échoue près de la rosée (SH < 4 K), le repli interpole entre la vapeur saturée et le premier point où le flash réussit. Le résultat est inchangé quand le flash réussit. Balayage SH par défaut : à partir de 1 K. Effet de bord : l'amorce mode 3 des modes 2 et 4 (SH = 0,5 K) réussit désormais. Les points qui convergeaient bougent dans la tolérance du solveur, et 6 points qui divergeaient (débits de plusieurs millions de kg/h) convergent maintenant. |
| 1.4 | corrigé | `check_opc` (RH ∈ [0,1] avec message « fraction », P > 0, x_in ∈ [0,1)…) ; `clamp` de `coil_mass.rs` sécurisé. Les 60 autres `clamp` n'ont **pas** été audités. |
| 1.5 | corrigé | `Table::parse` : plus aucune panique (`fnum`/`read` renvoient `Result`, contrôles `np`, `nh`, grille). Tests. |
| 1.6 | corrigé | `fluid_data_dirs()` / `locate_fluid_file()` : `$RUSTEVAP_DATA`, dossier de l'exécutable et parents, répertoire courant, arbre source. `run_cond` cherche aussi à la racine du cas. Noms de fichiers insensibles à la casse. `TABLE.EVP` et `table.cnd` sont acceptés. |
| 1.7 | documenté | README et commentaires harmonisés (type 2 = rifled, type 3 non supporté). La lecture des paramètres micro-ailettes n'a pas été ajoutée. |
| 1.8 | partiel | `knobs::KNOWN`, liste vérifiée contre les sources par un test. Les variables actives (hors `FLUID` et `TUBES`) sont signalées par `run_evap`, par `run_cond` et en pied de `SI.RES`. Les variables n'ont **pas** été renommées et la feature `diagnostics` n'a pas été créée. |
| 1.9 | corrigé | L'aide suit la cause : pression sous ou au-dessus de la table, enthalpie hors table à P valide (débit trop faible), cible de sortie. |
| 1.10 | corrigé | `Table::load` et `CoilGeometry::load` prennent `impl AsRef<Path>`. |
| §3 parsing | corrigé | `.DAT` : valeurs non numériques refusées avec la ligne fautive, nombre de slabs strict, `check_dimensions()` en CLI. `.opc` : libellé « outlet quality » lu. `evset.txt` : `htc` ∈ {1,2}, au plus 100 sections. `cdset.txt` : même règle de commentaires `!` sur toutes les lignes. Arguments CLI : options inconnues refusées, dossier accepté à n'importe quelle position, plus de panique dans `run_cond --psat`. |
| §3 options et doc | corrigé | Doc « fast mode » corrigée et mention retirée de l'en-tête de résultat. Docs des tables basse pression mises à jour. Doc de `solve_mode2_pressures` corrigée, et son `n_runs` est maintenant le vrai nombre d'itérations. EVAP.vel non trivial signalé comme ignoré. |
| §3 résultats | partiel | Avertissements condenseur en CLI (`CondResult::warnings`). SI.RES web : surchauffe par circuit et 1013,25 hPa par défaut. La tolérance Tsat des modes 1 et 3 web suit les 0,5 kPa du solveur. Non traités : l'écart sensible + latent ≠ total, et l'écriture de `Results/` par `run_cond`. |
| §3 code | corrigé | `FlowStateGuard` et `AirStateGuard` restaurent l'état englobant. Clippy corrigé. |
| 4.2 | corrigé | Job CI `test` (clippy `-D warnings` et tests), prérequis du build Pages. binaryen est installé et l'échec de `wasm-opt` est toléré. `rust-version = "1.82"`. Les tests nettoient leurs dossiers temporaires via `Drop`. |
| 4.3.3 | corrigé | Le pool web redémarre à la prochaine action de l'utilisateur au lieu de rester hors service. |
| Non traités | — | Renumérotation de l'option 7 du web, structures nommées pour `tubes`, performance des tables web, Git LFS, `cargo fmt` (le dépôt n'est pas formaté, donc rien n'est ajouté à la CI). |

## Suivi des corrections (24/12/2026)

| Sujet | Statut | Ce qui a été fait |
|---|---|---|
| Vitesse de calcul | fait | Un point d'évaporateur est 2,5 à 3,6 fois plus rapide sur PC et 2,2 à 2,7 fois en WASM. Lecture des tables sans allocation, recherche de ligne dichotomique, équation d'état évaluée par isotherme (`eos_iso.rs`). `EOS_DIRECT=1` redonne l'ancien calcul au bit près. |
| Solveur robuste (options 1 et 3) | réécrit | Il partait de 4 fois le débit estimé et s'arrêtait à la première sortie de table. Il encadre maintenant le débit et résout la pression d'entrée à chaque débit. Sur 232 points comparés (4 batteries, 7 fluides, dont 72 points de -40 à -29 °C) : 217 convergés, 11 sur un saut du calcul de batterie (état le plus proche, avec avertissement), 4 sans solution. L'itération EVAP en converge 191. |
| Non-convergence de l'itération EVAP | traité dans le web | Le point est repris par le solveur robuste, et le résultat le dit. Les points convergés ne changent pas. `run_evap` garde le comportement d'EVAP : état d'arrêt et avertissement. |
| Points sans solution | corrigé | Réponse en 1 s environ au lieu de 3 s sur PC (3 s dans le navigateur), avec la cause : débit limité par la perte de charge, ou sortie demandée plus chaude que l'air (refus immédiat). |
| Faux avertissement « not converged » | corrigé | L'itération s'arrête à 0,5 K de la cible, mais la batterie réévaluée pouvait afficher 0,51 K (R32, -5/+5 °C). |
| Sensible + latent ≠ total | déjà réglé | Corrigé par `eb73307`. Écart restant mesuré sur 87 points : 0,04 % au plus (total de la dernière itération, comme EVAP), 0 avec le solveur robuste. |
| §4.4.4 `run_cond` | corrigé | Écrit `Results/COND_SI.RES`, sauf avec `--no-write`. Pas `SI.RES`, que `run_evap` écrirait dans le même dossier. |
| Option 7 du web | corrigé à l'export | L'interface la présentait déjà comme une option à part ; l'export `SI.RES` aussi maintenant. Le numéro ne change pas dans l'API. |
| §4.2 CI | corrigé | `ci.yml` : clippy, tests et compilation WASM sur toutes les branches et les PR ; `pages.yml` l'appelle avant de déployer. |
| Options 2 et 4 (titre de sortie) | réécrit | Le Newton 2×2 propre au portage pouvait s'arrêter sur un débit absurde (1 131 t/h pour 3,7 kW). Remplacé par la recherche encadrée, dans le web et dans `run_evap`. Les points qui convergeaient bougent de 0,6 % au plus sur 205 points comparés, et de 1,2 % sur un point d'un autre tirage (56 points) où l'ancien arrêt était à 0,8 kPa de la cible. Environ 3 fois moins de calcul. |
| Option 8 | traité dans le web | Reprise par la recherche encadrée sur la plus petite surchauffe des circuits quand les boucles d'EVAP n'aboutissent pas. `run_evap` garde le comportement d'EVAP. |
| Option 7 du web, débit de départ trop élevé | corrigé | La sécante augmentait le débit au lieu de le baisser. Recherche encadrée quand elle n'aboutit pas : 14 échecs sur 14 résolus. |
| Condenseur, débit de départ trop élevé | corrigé | Quand l'itération sur le sous-refroidissement sort de la table, la recherche exacte du débit prend le relais (web et `run_cond`), avec un message. Une recherche qui atteint la limite de débit avant la cible rend l'état le plus proche, avec un avertissement. |
| Condenseur, air frais (< 17 °C environ) | corrigé | L'estimation initiale, 5 K sous la température du liquide, sortait de la table ; elle est ramenée à la température d'air. Avec le point précédent : 336 points en erreur ramenés à 112, dont 104 à débit imposé (débit hors de portée de la batterie). |
| Chaleur latente incohérente | signalé | La formule d'EVAP est conservée. Avertissement si la part latente sort de -3 à 103 % de la puissance ; note dans le web si elle s'écarte de plus de 5 % de la somme des rangs. |
| Onglet Sweep sur téléphone | corrigé | La grille des graphiques imposait 420 px. |
| Non traités | — | Structures nommées pour `tubes`, taille des tables web, Git LFS, `cargo fmt`, préfixe des variables d'environnement. Comparaisons avec EVAP-COND (330 et 212 cas) à refaire : les données ne sont pas dans le dépôt. |

---

## 1. Synthèse priorisée

| # | Gravité | Sujet | Confirmé à l'exécution |
|---|---|---|---|
| 1.1 | **Majeur** | Option « airflow adjust » sans effet dans le web (évap. et cond.) ; facteur constant 0,9786 en CLI évap., indépendant de T/P | oui |
| 1.2 | **Majeur** | « Tsat d'entrée » calculée de 3 façons différentes : faux pour les mélanges (R407C : 5,00 °C demandé, −1,15 °C affiché) | oui |
| 1.3 | **Majeur** | Surchauffe cible < 1 K (modes 3 et 8) : erreur « sortie de table » trompeuse ; le balayage SH par défaut commence à 0 | oui |
| 1.4 | **Majeur** | Panique (abort + core dump) en CLI si l'humidité relative est donnée en % ; `clamp(min > max)` est un risque latent | oui |
| 1.5 | **Majeur** | `Table::parse` panique sur un fichier tronqué ou vide au lieu de renvoyer `Err` (trap WASM avec `panic = "abort"`) | oui |
| 1.6 | **Majeur** | `run_evap` ne marche que lancé depuis la racine du dépôt ; `run_cond` dépend d'un chemin absolu figé à la compilation | oui |
| 1.7 | Moyen | Tubes micro-ailettes (type 3) inutilisables alors que le README les annonce | lecture |
| 1.8 | Moyen | ~200 variables d'environnement, dont des noms génériques (`PARALLEL`, `FILM`, `FRAC`…) qui changent les résultats sans le signaler | oui (`PARALLEL=1`) |
| 1.9 | Moyen | Message d'aide d'erreur faux (« flow too high: lower it ») quand le débit est trop **faible** ou la surchauffe trop petite | oui |
| 1.10 | Moyen | Chemin non UTF-8 : bascule silencieuse sur `EVAP.dat` du répertoire courant | lecture |
| 2.x | Mineur | Parsing permissif, options mortes, incohérences d'export et de doc | voir §2 |
| 3.x | Amélioration | CI de tests, robustesse, performance web, maintenabilité | voir §3 |

---

## 2. Bugs (détail)

### 1.1 Option « airflow adjust » : sans effet dans le web, constante en CLI

**Constat**

- CLI évaporateur : `src/evap/driver.rs:23` et `:1095-1096` multiplient le débit d'air par une **constante** `AIRFLOW_ADJUST_FACTOR = 0.9786`, « mesurée sur EVAP1n ». La correction ne dépend donc ni de la température ni de la pression de l'air.
- Web évaporateur : `evap-wasm/src/api.rs:585` positionne `geo.airflow_adjust`, mais seul `driver::solve` lit ce champ. `simulate_inner` appelle les solveurs directement, donc **la case à cocher n'a aucun effet**.
- Condenseur (CLI et web) : `src/cond/coil.rs:148-158` calcule bien `corr_air = (p/101.325 · 299.82/T)^0.64`, puis la remplace par `1.0` sauf si la variable `COND_AIR_CORR` est définie. L'option est donc sans effet. C'est peut-être voulu (reproduction d'EVAP-COND), mais ce n'est pas documenté.

**Reproduction (API web, Coil1, mode 6, 27 °C)**

```
evap web airflow_adjust=false: Q=11339.709 W
evap web airflow_adjust=true:  Q=11339.709 W
cond web airflow_adjust=false: Q=10698.041 W
cond web airflow_adjust=true:  Q=10698.041 W
```

**Conséquences** : un même cas donne des résultats différents en CLI et dans le web dès que l'option est active. Le README (l. 170) promet « temperature and pressure correction of the air flow », ce que ni l'un ni l'autre ne fait.

**Correctif proposé**
1. Déplacer l'application du facteur dans une fonction commune (par exemple `CoilGeometry::effective_airflow(air)`) appelée par le driver **et** par l'API.
2. Remplacer la constante 0,9786 par la loi en T/P (celle du condenseur, `^0.64`), après vérification contre EVAP-COND sur au moins deux conditions d'air différentes d'EVAP1n.
3. Si EVAP-COND ignore vraiment la correction côté condenseur, le dire dans le README et dans l'infobulle web, ou masquer l'option côté condenseur.

### 1.2 « Tsat d'entrée » : trois définitions, fausse pour les mélanges

**Constat** : selon le chemin d'exécution, la « Tsat d'entrée » vaut :

| Chemin | Définition | Référence |
|---|---|---|
| CLI mode 3 | T réelle à (P_in, x_in) via `pq_flash` | `src/evap/run.rs:479-482` |
| CLI mode 6 | valeur saisie (point de **rosée**) | `src/evap/run.rs:573` |
| CLI modes 2/4/5/7/8 | **rosée** `sat_at_p(p_in, false)` | `src/evap/driver.rs:92` (`run_from_coil`) |
| Web (tous modes) | **bulle** `sat_at_p(p_in, true)` | `evap-wasm/src/api.rs:1023-1024` |

Pour un fluide pur, ces valeurs coïncident. Pour un mélange zéotrope, elles diffèrent du glissement de température.

**Reproduction (API web, mode 6, Tsat_in demandée = 5,00 °C)**

```
R32:   requested Tsat_in 5.00 °C -> web t_sat_in_c  5.00 °C
R407C: requested Tsat_in 5.00 °C -> web t_sat_in_c -1.15 °C
R454B: requested Tsat_in 5.00 °C -> web t_sat_in_c  3.70 °C
```

L'utilisateur saisit 5 °C et lit −1,15 °C dans « Inlet / outlet Tsat ». L'entrée est en bulle et la sortie en rosée (`t_sat_out_c`), donc l'écart affiché mélange perte de charge et glissement. La ligne « Inlet and outlet temperatures » des `SI.RES` (CLI `driver.rs:1325`, BT.RES `driver.rs:1619`, web `point.js:335`) utilise aussi cette Tsat au lieu de la vraie température d'entrée.

**Correctif** : choisir une convention unique et la documenter. Par exemple :
- `t_sat_in` = rosée à P_in (cohérent avec l'entrée du mode 6 et la sortie) ;
- un champ distinct `t_in` = T à (P_in, x_in), à utiliser dans la ligne « Inlet temperature » de `SI.RES`.

Ajouter un test sur R407C.

### 1.3 Surchauffe cible < 1 K : échec avec un message trompeur

**Constat** : la cible d'enthalpie est calculée par `table.tp_flash(T_sat + SH, P)` (`src/evap/run.rs:181-192`, idem en mode 8 dans `driver.rs:402-406`). Juste au-dessus de la courbe de rosée, le flash TP de la table échoue (`TPFLSH-dx`, saut de titre > 0,5 entre deux nœuds), là où EVAP appelle REFPROP. Le mode 7 traite déjà le cas `SH == 0` (`driver.rs:110`), mais pas les modes 3 et 8.

**Reproduction (API web, Coil1, R32, Tsat_out 5 °C)**

```
mode 3, sh_k = 0   -> ERR ... Engine detail: TPFLSH target: TPFLSH-dx
mode 3, sh_k = 0.1 / 0.3 / 0.5 -> même erreur
mode 3, sh_k = 1.0 -> OK (mais "not converged", x_out = 0.996)
mode 8, sh_k = 0   -> ERR ... TPFLSH(mode 8 outlet): TPFLSH-dx
```

Le message affiché à l'utilisateur dit « A refrigerant state left the property table … pressure drop too large (flow too high: lower it…) », ce qui est sans rapport avec la cause.

L'onglet **Sweep** propose par défaut un balayage de surchauffe de **0** à 15 K (`web/js/sweep.js:39`) : les premiers points échouent systématiquement.

**Correctif**
- Calculer `h_target` sans flash TP près de la rosée. Pour R32 et les fluides à EOS, évaluer l'EOS à (T_sat + SH, v_v de saturation `sat_at_p(p,false).vv`). Sinon, prendre `h_dew + cp_v · SH` avec `cp_sat(p, true)`. En dernier recours, se replier sur `h_dew` si SH ≈ 0.
- À défaut, refuser explicitement `sh_k < 1` avec un message clair.
- Faire démarrer le balayage par défaut à 1 K.

### 1.4 Panique CLI avec humidité relative en % (et `clamp` risqué)

**Constat** : `parse_opc` (`src/evap/opc.rs:174-183`) ne vérifie pas les plages : il contrôle seulement que les valeurs sont finies. Avec RH = 50 au lieu de 0,5, l'humidité absolue d'entrée devient négative, puis `src/evap/coil_mass.rs:270` exécute `(…).clamp(0.0, w_air_in)` avec `w_air_in < 0`. `f64::clamp` **panique** si `min > max`.

**Reproduction**

```
$ run_evap <cas warm avec RH=50> --no-write
thread 'main' panicked at …/f64.rs:1643:9:
min > max, or either was NaN. min = 0.0, max = -3.944474446319151
Abandon (core dump)
```

Pile : `coil_mass::air_block_literal` (l. 270) ← `core::evaluate_flows` ← `run::solve_mode3`.

L'API web valide RH entre 0 et 100 % (`common.rs:check_air`), donc ce cas précis n'y arrive pas. Mais l'API elle-même prévoit qu'une rangée peut sortir avec une humidité **négative** (`api.rs:876`, avertissement « negative outlet air humidity on a row »). Si ce `w_out < 0` alimente la rangée suivante, le même `clamp` panique. Dans le navigateur, une panique avec `panic = "abort"` produit un *trap* WASM : le worker est tué, et après 3 traps le pool entier est déclaré mort (`web/js/pool.js`, `MAX_CRASHES = 3`) jusqu'au rechargement de la page.

Le code contient **61 appels à `.clamp(`** dans `src/`. Chacun panique si la borne haute calculée devient inférieure à la borne basse.

**Correctif**
- Validation commune des entrées (RH ∈ [0,1], T, P > 0, débit > 0, x_in ∈ [0,1), nombre de sections) dans le cœur, utilisée par la CLI **et** le web. Les fonctions `check_air` et `check_flow_sections` existent déjà dans `evap-wasm/src/common.rs` et peuvent être déplacées dans `rustevap`.
- À `coil_mass.rs:270`, remplacer par `.min(w_air_in).max(0.0)`, ou sécuriser `w_air_in = w_air_in.max(0.0)` en amont. Auditer les autres `clamp` dont une borne est calculée.

### 1.5 `Table::parse` panique au lieu de renvoyer une erreur

**Constat** : `Table::parse` renvoie `Result`, mais :
- `fnum` (`src/evap/table.rs:79-83`) fait `panic!("invalid number")` ;
- `lines[ln]` et la fermeture `read` (`table.rs:318-330`) indexent sans borne et paniquent en fin de fichier ;
- rien ne vérifie que `nh + 2 <= NJ` (102). Une table plus large déborde sur la ligne de pression suivante.

**Reproduction**

```
PANIC [Table::parse truncated]: index out of bounds: the len is 40 but the index is 40
PANIC [Table::parse empty]:     index out of bounds: the len is 0 but the index is 0
```

**Impact** : en CLI, un `TABLE/table.evp` tronqué fait planter le programme au lieu d'afficher une erreur. En web, `Registry::load` (`common.rs`) parse le texte reçu par `fetch`. Une réponse tronquée ou une page d'erreur HTML servie avec un code 200 (CDN, proxy) déclenche un trap WASM.

**Correctif** : faire renvoyer `Result` à `fnum` et `read`, contrôler `ln < lines.len()`, `np >= 2`, `1 <= nh <= NJ-2`, et propager avec `?`. Ajouter un test « fichier tronqué ou vide → `Err` ».

### 1.6 Résolution des tables : CLI dépendante du répertoire courant

**Constat**

- `run_evap` : sans `TABLE/table.evp` dans le cas, la table est `data/fluids/<FLUID>.evp`, un chemin **relatif au répertoire courant** (`src/evap/table.rs:107-111`, `driver.rs:68-77`).
- `run_cond` : `fluid_cond_table_path` utilise `env!("CARGO_MANIFEST_DIR")` (`src/cond/driver.rs:456-460`), un chemin **absolu figé à la compilation**. Il fonctionne sur la machine de build mais pas si le binaire est copié ailleurs. `attach_low` fait de même (`table.rs:274-277`).

**Reproduction**

```
$ cd /ailleurs && /…/RustEvap/target/release/run_evap /…/RustEvap/examples/evap-cond --no-write
run_evap: data/fluids/R32.evp: No such file or directory (os error 2)
$ cd /ailleurs && /…/RustEvap/target/release/run_cond /…/RustEvap/examples/evap-cond
m_ref 305.261 kg/h … (fonctionne)
```

Le README annonce « R32 (built in) », ce qui n'est vrai que pour le WASM.

**Correctif** : un seul résolveur, par exemple `fluids::locate(name, ext)`. Ordre de recherche : `$RUSTEVAP_DATA` (ou `$EVAP_FLUIDS`, déjà utilisé pour les `.FLD`), puis `<exe>/../data/fluids` et `<exe>/data/fluids`, puis `CARGO_MANIFEST_DIR` pour le développement. Optionnellement, une feature `embed-r32` qui embarque R32 comme le WASM.

Points voisins :
- casse incohérente des noms de table : `TABLE/table.evp` (évap.) contre `TABLE/TABLE.CND` (cond.) ;
- `run_cond` ne cherche que dans `HX/`, alors que `run_evap` accepte aussi la racine du cas (`find`, `driver.rs:60`) ;
- sous Linux, un fichier `EVAP.DAT` en majuscules (fréquent avec des fichiers venant de Windows) n'est pas trouvé. Une recherche insensible à la casse est souhaitable.

### 1.7 Tube micro-ailettes (type 3) : annoncé mais inutilisable

**Constat**
- `CoilGeometry::parse` met toujours `microfin_height = 0` et `microfin_angle = 0` (`src/evap/geom.rs:315-316`, idem `api.rs:189-190`). Aucun format d'entrée ne permet de les renseigner.
- Le cœur évaporateur rejette alors tout tube de type 3 (`core.rs:1379-1385`). Côté condenseur, Shah et Traviss renvoient « tube type 3 not supported » (`cond/section.rs:333, 411`).
- L'API web n'accepte que les types 1 et 2 (`api.rs:245`).
- Le README (l. 23) annonce pourtant « smooth / grooved / **micro-fin** tubes ».
- Les commentaires se contredisent sur la numérotation : `refrig.rs:156` dit « 1 = smooth, 2 = microfinned, 3 = other » et `thome.rs:48` dit « 2 = microfinned », alors que l'API dit « 2 (rifled) » et « 3 (microfin) ».

**Correctif** : soit lire les deux paramètres (par exemple dans `line1_extra`, ou via des champs JSON dans l'API), soit retirer « micro-fin » du README et le code mort associé. Dans les deux cas, harmoniser les commentaires sur les types de tubes.

### 1.8 Variables d'environnement : noms génériques qui changent la physique

**Constat** : environ 200 interrupteurs sont lus via `knob_set!` et `knob_var!` (voir `grep -rn 'knob_' src`). Beaucoup modifient le modèle (`HAIR_MULT`, `HVAP_MULT`, `OLD_*`, `F_OVERRIDE`…), et plusieurs ont des **noms génériques** qu'un utilisateur peut avoir définis pour autre chose : `PARALLEL` (variable connue de GNU parallel), `FILM`, `FRAC`, `META`, `POUT`, `FLOWS`, `FLOWS0`, `MASSK`, `COLLK`, `DPMM`. Le résultat ne signale nulle part qu'un interrupteur est actif.

**Reproduction**

```
$ run_evap tests/data/warm --no-write
mode 3 : Q=21.571 kW … T_air_out=15.47 C …
$ PARALLEL=1 run_evap tests/data/warm --no-write
mode 3 : Q=21.571 kW … T_air_out=19.96 C …   <- +4,5 K sur l'air, Q identique (bilan incohérent)
```

**Correctif**
1. Préfixer tous les interrupteurs (`RUSTEVAP_…`), ou au minimum les noms génériques.
2. Rendre les interrupteurs de diagnostic qui changent la physique disponibles uniquement avec une feature Cargo `diagnostics`, désactivée par défaut.
3. Ajouter `knobs::active()` qui liste les variables reconnues présentes. Les afficher en `WARNING` dans la sortie de `run_evap` et `run_cond` et en pied de `SI.RES`.
4. Documenter la liste (un tableau généré suffit).

### 1.9 Message d'aide trompeur sur les erreurs de table

`evap-wasm/src/common.rs:120` ajoute à toute erreur de propriété l'aide « Usually a pressure drop too large… (flow too high: lower it…) ». On obtient ce message dans des cas où la cause est inverse ou différente :
- mode 6 à 1 kg/h (débit trop **faible** : le bilan de section dépasse la température d'air, `PHFLSH(section) h=707`) ;
- surchauffe cible < 1 K (§1.3) ;
- Tsat hors table.

**Correctif** : choisir l'aide selon la routine et le contexte. Par exemple : `TPFLSH target` donne « superheat too small », `PHFLSH(section)` avec P dans la table donne « enthalpy beyond the table: flow too low or air too hot », et une P sous `pmin` donne « pressure drop too large ». Côté moteur, empêcher qu'une section dépasse la température de l'air (borne sur Q), ce qui ferait disparaître le cas « débit trop faible ».

### 1.10 Chemins non UTF-8 : bascule silencieuse sur un autre fichier

`src/evap/driver.rs:1289-1290` :

```rust
Table::load(table_path(case).to_str().unwrap_or("TABLE/table.evp"))?;
CoilGeometry::load(dat.to_str().unwrap_or("EVAP.dat"))?;
```

Si le chemin du cas n'est pas UTF-8, le programme charge **un autre fichier**, celui du répertoire courant, sans prévenir. **Correctif** : faire prendre `&Path` à `Table::load` et `CoilGeometry::load`.

---

## 3. Bugs mineurs et incohérences

### Parsing des entrées
- **`.DAT`** (`geom.rs`) :
  - `nums()` ignore silencieusement les jetons non numériques. Une faute de frappe dans la table de circuits n'est détectée qu'indirectement, avec un message déroutant : `2,3x,4` donne « tube 31 linked to itself », `3O` dans les largeurs de rangées donne « following tube 61 is outside the coil ». Il faut une erreur explicite (« valeur invalide ligne N : `3x` »).
  - `n_slabs` : `parse().unwrap_or(1)` masque une ligne invalide.
  - Débit d'air et puissance ventilateur absents : valeurs par défaut silencieuses (50 m³/min, 100 W). Un avertissement est nécessaire.
  - Les dimensions négatives ou incohérentes (ID ≥ OD, épaisseur d'ailette ≥ pas…) sont acceptées par `CoilGeometry::parse`. Seul le web les contrôle (`CoilDto::check_values`). La CLI n'a aucune validation géométrique : déplacer `check_values` dans le cœur.
- **`.opc` évaporateur** (`opc.rs`) :
  - le repli par libellés ne lit pas le titre de sortie (`x_out_target`), donc un mode 2/4 au format libellé échoue (« outlet quality missing ») ;
  - `x_in` vaut 0,2 par défaut sans avertissement.
- **`evset.txt`** : `htc` n'est pas validé (toute valeur ≠ 1 est traitée comme Thome ?) et `n_sections` n'a pas de borne haute (le web limite à 20).
- **`COND.opc` / `cdset.txt`** (`cond/driver.rs:34-90`) : seule la 1re ligne de `cdset.txt` retire les commentaires `!`. Un commentaire contenant une virgule sur une autre ligne fait échouer le parsing. Le comportement diffère de `value_after_sep` côté évaporateur. Il faut une fonction commune.
- **Arguments CLI** : les options inconnues sont ignorées. Une faute de frappe comme `--nowrite` provoque l'écriture des résultats. Le dossier doit être en 1re position : `run_evap --no-write cas` cherche le cas `--no-write`. `run_cond --psat` utilise `expect` et panique sur une entrée invalide.

### Options mortes ou documentation obsolète
- **« Fast mode »** : l'infobulle (`web/index.html:147`) dit que l'option « no longer changes the result », et `core.rs:538` confirme qu'elle n'agit qu'avec `FLOW_SPLIT_OUTER`. Pourtant la case est cochée par défaut, « · fast mode » s'affiche dans l'en-tête de résultat, et la doc de `api.rs` (`SimRequest::fast`) promet « About 6× faster; MAPE 0.550 → 0.567 % ». Il faut retirer l'option ou corriger la doc.
- **`velocity.rs`** (lecture de `EVAP.vel`) est du **code mort** : il n'est utilisé que par ses propres tests. Les fichiers `.vel` des exemples sont ignorés sans le dire. Il faut les brancher ou supprimer le module, et avertir si un `.vel` non trivial est présent.
- **`solve_mode2_pressures`** (`driver.rs:911-914`) : la doc dit « Mode 2 … Also used for modes 4 and 7 », mais seule l'option 7 **du web** l'utilise. `n_runs: 40` est codé en dur au lieu du nombre d'itérations réel.
- **Option 7** : le web utilise le numéro 7 pour « Tsat entrée + Tsat sortie imposées », qui n'est pas l'option 7 d'EVAP (`api.rs:372-374`). L'export `SI.RES` du web écrit « option 7 », ce qui prête à confusion avec EVAP. Il faut un autre numéro (par exemple 17), comme pour les options 13 et 14 du condenseur.
- **Tables basse pression** : 6 sont désormais versionnées (R32, R22, R134a, R1234yf, R152a, Propane, commit `2392ddc`), mais plusieurs textes disent encore « Only the R32 one is shipped » :
  - README l. 72 et l. 367 ;
  - `build_web.sh:23-24` (« The list is empty in a plain checkout… not committed ») ;
  - `table.rs:269` ;
  - commentaire de test `table.rs:1391`.

### Résultats et exports
- **Condenseur** : aucun avertissement quand la recherche de débit n'atteint pas la cible. `iterate_subcooling` s'arrête après 25 évaluations, et `solve_flow` renvoie « l'évaluation la plus proche » si la cible n'est pas encadrée. L'évaporateur, lui, a `OutletTargets::warnings`. Il faut l'équivalent côté condenseur (sous-refroidissement, Q, Tsat de sortie).
- **`SI.RES` du web** (`point.js:351`) : la surchauffe des tubes de sortie est calculée avec la Tsat de sortie **mélangée**, alors que le tableau des circuits utilise la pression propre à chaque circuit.
- **Pression atmosphérique par défaut** (`point.js:187` et `:340`) : `req.air_p_hpa ?? 985` (ancienne valeur) alors que la valeur par défaut est partout 1013,25 hPa.
- **Résultat web** : `q_total_w` vient de `run.q_total`, et `q_sens_w`/`q_lat_w` de l'évaluation `cr`. Quand une réévaluation a lieu (option 7 du web, solveur robuste), sensible + latent ≠ total et le SHR est biaisé.
- **Mode 1/3 du web** : l'avertissement sur la Tsat de sortie utilise 0,1 K, alors que le solveur s'arrête à 0,5 kPa. À basse pression, 0,5 kPa correspond à plus de 0,1 K, ce qui produit de faux avertissements.
- `run_cond` n'écrit aucun fichier `Results/*.RES`, contrairement à `run_evap`. L'export `SI.RES` du condenseur n'existe que dans le web.

### Code
- **État global** : les gardes `FlowStateGuard` et `AirStateGuard` (`core.rs:74-84, 198-211`) **ne restaurent pas** l'état précédent à leur destruction : elles remettent `(false, None)`. Les gardes `GroupModeGuard`, `FixedFlowsGuard` et `FastBalanceGuard` le restaurent. Avec des imbrications (mode 8 → `solve_mode3`, mode 7 → pré-solve mode 3), l'état devient implicite et fragile. Il faut uniformiser : sauvegarder et restaurer.
- **Clippy** : `air_dp.rs:711`, `law.map_or(true, …)` à remplacer par `law.is_none_or(…)`.

---

## 4. Améliorations recommandées

### 4.1 Robustesse et API
1. **Aucune panique sur une entrée utilisateur** : `Table::parse`, `fnum`, `clamp` à bornes calculées, `expect` des binaires. Ajouter un test de fuzz léger sur `simulate` et `simulate_cond` (grille d'entrées extrêmes) qui vérifie « `Ok` ou `Err`, jamais de panique ». Une sonde de ce type, avec 22 cas, a servi pour cette revue.
2. **Validation centralisée** dans `rustevap` (géométrie, `.opc`, settings), partagée par la CLI et le web, avec des messages qui citent le fichier et la ligne.
3. **Structures nommées** à la place des tuples positionnels : `CaseResult::tubes: Vec<(f64, f64, f64, f64, f64, f64)>` est accédé par `.3`, `.4`, `.5` à plusieurs endroits (`driver.rs`, `api.rs`), ce qui favorise les erreurs d'indice.
4. **Constantes de solveur calibrées sur un seul cas** (`M7_RELAX` = 0,695 et `M7_TOLS` = 0,2, réglés pour retrouver « SH 5,11 » sur m00022, `driver.rs:243-292`) : documenter ce choix et vérifier sur le plan d'expériences complet qu'il ne dégrade pas les autres cas.

### 4.2 Tests et CI
1. **Pas de CI de tests** : `.github/workflows/pages.yml` construit et déploie sans lancer `cargo test`. Ajouter un job `test` (`cargo fmt --check`, `cargo clippy -D warnings`, `cargo test --release --workspace`) et en faire un prérequis de `deploy` (`needs:`).
2. **Tests d'intégration des binaires** (`tests/cli.rs` avec `std::process::Command`) : lancement hors de la racine, codes de sortie, `--no-write`, fichiers manquants ou corrompus.
3. **Tests de cohérence CLI/web** pour l'évaporateur, comme `parity_with_run_cond` pour le condenseur. Ils auraient détecté les points 1.1 et 1.2.
4. **Tests mélanges** : Tsat d'entrée et de sortie sur R407C ou R454B.
5. Les tests écrivent dans `std::env::temp_dir()` et ne nettoient qu'en cas de succès (`driver.rs:1371-1404`). Il faut un nettoyage via `Drop`.

### 4.3 Web et performance
1. **Taille des données** : chaque table `.evp` ou `.cnd` pèse environ 2,3 Mo de texte. Elle est téléchargée et parsée **par worker** (jusqu'à 12), et le `.wasm` embarque environ 3,8 Mo de texte (R32 + R32.low). Pistes :
   - format binaire compact (f32/f64 bruts) ou fichiers pré-compressés (`.gz` ou `.br`) ;
   - ne plus embarquer R32 (le charger comme les autres) pour alléger le démarrage ;
   - partager la table parsée entre workers, ou au moins mutualiser le `fetch` via le cache HTTP.
2. **CI Pages** : `wasm-opt` n'est utilisé que s'il est installé, ce qui n'est pas le cas sur `ubuntu-latest`. Installer binaryen dans le workflow pour réduire le `.wasm`.
3. **Pool de workers** : 3 traps successifs mettent le moteur définitivement hors service. Après correction du §1.4, prévoir un bouton « Redémarrer le moteur » plutôt qu'un rechargement de page.
4. Retirer les options sans effet (fast mode, airflow adjust tant qu'il n'est pas corrigé) pour ne pas induire l'utilisateur en erreur.

### 4.4 Dépôt et outillage
1. Déclarer `rust-version` dans `Cargo.toml` : le code utilise `Option::is_none_or` (Rust ≥ 1.82), alors que le README dit seulement « recent stable ».
2. `data/fluids` pèse 56 Mo de texte versionné : envisager Git LFS ou des archives compressées, surtout si d'autres tables basse pression sont ajoutées (2,3 Mo chacune).
3. Documenter la liste des variables d'environnement (§1.8) et les séparer en « options utilisateur » (`FLUID`, `TUBES`, `EVAP_FLUIDS`) et « diagnostics ».
4. `run_cond` : ajouter l'écriture des résultats (`Results/SI.RES`) et `--no-write`, par symétrie avec `run_evap`.

---

## 5. Plan d'action suggéré

| Priorité | Actions | Effort |
|---|---|---|
| P1 | §1.4 et §1.5 (aucune panique), §1.6 (chemins), §1.1 (airflow adjust), CI de tests | 1–2 j |
| P2 | §1.2 (Tsat mélanges), §1.3 (SH < 1 K), §1.9 (messages), avertissements condenseur | 1–2 j |
| P3 | §1.8 (variables d'environnement), §1.7 (micro-ailettes), options mortes, docs obsolètes, `velocity.rs` | 1 j |
| P4 | Performance web (format des tables), structures nommées, gardes d'état | selon besoin |

---

## Annexe : reproduire les constats

```bash
# 1.6 : run_evap hors de la racine
cd /tmp && /chemin/RustEvap/target/release/run_evap /chemin/RustEvap/examples/evap-cond --no-write

# 1.8 : variable d'environnement générique
./target/release/run_evap tests/data/warm --no-write
PARALLEL=1 ./target/release/run_evap tests/data/warm --no-write

# 1.4 : RH en % -> panique
cp -r tests/data/warm /tmp/rhcase   # puis mettre 50 sur la ligne "relative humidity" de HX/EVAP.opc
./target/release/run_evap /tmp/rhcase --no-write
```

Les constats 1.1, 1.2, 1.3, 1.5 et 1.9 ont été obtenus avec un petit binaire lié à `rustevap` et `evap_wasm` (profil `panic = "unwind"` pour intercepter les paniques). Il appelle `evap_wasm::api::simulate`, `cond_api::simulate_cond` et `Table::parse` avec les entrées citées dans chaque section.

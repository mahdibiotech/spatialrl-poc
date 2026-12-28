[🇬🇧 English](README.md) · [🇫🇷 Français](README.fr.md)

# SpatialRL-POC

Preuve de concept reproductible : cartographie spatiale des états cellulaires de la lèvre rhombique fœtale, projection sur un médulloblastome de Groupe 3, analyse de la niche périvasculaire et intégration d’une couche métabolomique (MSI).

Conçu comme réponse technique à une offre d’ingénieur en transcriptomique spatiale / génomique du cancer au sein de l’équipe Génomique et Développement des cancers de l’enfant de l’Institut Curie.

## Périmètre et précautions

- **Données 100 % simulées, avec vérité terrain.** Les profils d’expression sont synthétiques (les symboles de gènes servent d’étiquettes de lisibilité). Le POC évalue une méthode : peut-on retrouver une structure connue, avec quelle erreur, et où le pipeline échoue-t-il ? Il ne démontre aucune biologie.
- Les trois méthodes de déconvolution sont des implémentations maison (NNLS ; mélange de Poisson par EM ; Poisson-EM avec effet de plateforme, dans l’esprit de RCTD), choisies pour fonctionner sans dépendances lourdes. Elles ne remplacent pas cell2location / RCTD / Tangram sur des données réelles (voir docs/real_data_adapters.md).
- Le Snakefile n’a pas été exécuté dans l’environnement de développement car Snakemake n’y était pas installé ; la logique est testée via la CLI (make all, make test).

## Lancer

    conda env create -f environment.yml
    conda activate spatialrl
    make all
    make test

Le workflow dure environ 30 secondes : simulation, déconvolution, robustesse, niche, intégration MSI et rapport. Le dépôt documente également les options de lancement via Snakemake et Docker.

Les résultats sont écrits dans results/ : SpatialRL-POC_onepager.pdf, figure_synthese.png, report.md et results.json.

Les exécutions sont déterministes (graine définie dans config.yaml) : deux exécutions donnent des résultats identiques.

## Résultats documentés

Configuration : graine 42, 2 × 2 500 spots, 400 gènes et 8 états cellulaires.

| Méthode | r moyen | RMSE | Distance Jensen–Shannon |
|---|---:|---:|---:|
| NNLS | 0,923 | 0,053 | **0,168** |
| Poisson-EM | 0,973 | 0,049 | 0,219 |
| Poisson-EM + effet plateforme | **0,975** | **0,038** | 0,200 |

Les métriques ne désignent pas un gagnant universel : NNLS obtient la meilleure distance Jensen–Shannon, en partie parce qu’il produit des zéros exacts et que cette métrique pénalise les petites masses parasites. Le choix de la métrique constitue donc un véritable arbitrage.

Autres observations documentées :
- **Petit nombre de cellules de référence :** r = 0,95 avec 3 cellules de référence par état et 0,99 avec 200. Cette dégradation modérée reflète la bonne séparation des états simulés ; les données réelles peuvent être plus difficiles.
- **Niche périvasculaire :** retrouvée dans les deux coupes simulées (RL_stem fœtal z = 5,4 ; tumeur G3 z = 5,9), avec des contrastes estimés proches des valeurs simulées.
- **Recalage MSI :** l’erreur de recalage passe de 4,2 à 0,16 spots ; la corrélation ion–état est approximativement doublée après recalage dans l’exemple documenté.

## Limites identifiées

1. **Détection ligand–récepteur faible :** une seule paire positive sur quatre est détectée à q < 0,05 (VEGFA→KDR fœtal). Le modèle nul par décalage torique est conservateur lorsque le ligand est exprimé largement dans la tumeur.
2. **Faux positifs élevés dans les contrôles fœtaux :** 15 % (6/40) à q < 0,05 au lieu de 5 %. Les gènes dits neutres conservent probablement une structure liée aux états cellulaires. Pistes : contrôles appariés en expression, modèle nul stratifié, davantage de permutations et plus de contrôles.
3. **Contrastes de niche compositionnels :** l’enrichissement d’un état diminue mécaniquement les autres. Les contrastes négatifs significatifs doivent être interprétés avec des modèles compositionnels sur données réelles.
4. **Hypothèses de recalage MSI :** l’ancre ion–état est supposée connue et la transformation rigide. Sur tissu, une coloration H&E, une coupe adjacente, une coloration post-MSI et une transformation non rigide peuvent être nécessaires.
5. **Épissage alternatif (OTX2, NCB 2024) :** non traité. Les données spatiales short-read limitent l’analyse des isoformes ; les lectures longues sont une piste.

## Structure

    src/spatialrl/  simulate · deconv · niche · coregister · geometry · report · cli
    tests/          test bout en bout (configuration réduite)
    docs/           real_data_adapters.md · plan_90_jours.md · email_candidature.md
    Snakefile · Makefile · Dockerfile · environment.yml · config.yaml

## Auteur

**Mahdi Attabi** · [GitHub](https://github.com/mahdibiotech)
# Projet_ModMol

# Introduction: 

Dans ce projet, nous nous intéressons à un complexe protéine/ligand issu de la *Protein Data Bank*, en l’occurrence la structure 3LS4, qui met en jeu un anticorps et le **Δ⁹-tétrahydrocannabinol (THC)**, principale molécule psychoactive du **cannabis**. Dans ce système, **la protéine est un fragment d’anticorps de type Fab**, tandis que le **ligand correspond au THC,** identifié dans la structure sous forme d’une petite molécule organique hydrophobe. Ce choix est pertinent car il s’agit d’un complexe de taille raisonnable, bien résolu expérimentalement, et représentatif des interactions protéine/petite molécule couramment étudiées en modélisation moléculaire.

# Objectif principal : 

L’objectif principal du projet est de reproduire et d’analyser la formation d’un complexe moléculaire optimal entre cette protéine et son ligand. Dans un premier temps, le complexe est sélectionné depuis la base PDB, puis préparé pour les calculs (nettoyage de la structure, ajout des hydrogènes, préparation du ligand). Le ligand étudié est donc le THC, tandis que la protéine joue le rôle de récepteur.

# Les différentes étapes du projet : 

## a) Docking moléculaire :

La première étape pratique consiste à réaliser un docking moléculaire. Un docking aveugle (rigide) sera effectué afin de prédire les sites de liaison possibles du THC sur l’anticorps, sans imposer a priori la position expérimentale. Cette étape permet d’évaluer si les méthodes de docking sont capables de retrouver la poche de liaison observée dans la structure cristallographique. Un docking flexible pourra ensuite être envisagé pour affiner les interactions et tenir compte de la flexibilité du ligand, voire de certains résidus de la protéine.   

Pymol et VMD ont été utilisé pour cette partie, afin d'extraire la protéine et le ligand du fichier initial du complexe moléculaire (3LS4.pdb) et de les placer dans 2 fichiers différents (ligand.pdb et protein.pdb) au format pdb.

## b) Simulation de dynamique moléculaire : 

Une fois une conformation plausible du complexe obtenue, une simulation de dynamique moléculaire (DM) sera réalisée. Cette étape consiste à simuler l’évolution du système au cours du temps (sur plusieurs nanosecondes) afin d’observer le comportement du complexe dans un environnement plus réaliste (solvant, température). La dynamique moléculaire permet notamment d’évaluer la stabilité de la liaison entre le THC et l’anticorps, ainsi que les ajustements structuraux éventuels de la protéine.

## c) Analyse des résultats de la simulation :

Enfin, les résultats de la simulation seront analysés en détail. Plusieurs indicateurs pourront être étudiés, tels que la stabilité structurale (RMSD), la flexibilité des résidus (RMSF), le nombre de liaisons hydrogène, ou encore les interactions hydrophobes entre le ligand et la protéine. Ces analyses seront présentées sous forme de graphes et permettront de conclure sur la stabilité et la pertinence du complexe obtenu.

# Résumé : 

Ainsi, ce projet permet de suivre l’ensemble des étapes classiques de la modélisation moléculaire d’un complexe protéine/ligand, depuis la sélection d’une structure expérimentale jusqu’à l’analyse dynamique du système. L’étude du complexe entre l’anticorps et le THC constitue un modèle intéressant pour comprendre les mécanismes de reconnaissance moléculaire et les interactions non covalentes impliquées dans la formation de complexes stables.

# Compétences acquisent :

- Maitrise d'enchaînement de procédés conduisant à l'obtention d'un complexe moléculaire optimal.
- Utilisation de bases de données structurales : Protein Data Bank
- Réalisation de docking moléculaire
- Compréhension et étude des interactions ligand-protéine
- Traitement et visualisation des données
- Rédaction d'un rapport
- Travail en équipe
- Organisation du projet

# Logiciels utilisés : 

<ins>Logiciels pour la visualisation et préparation des structures </ins> :

- PyMOL: Visualisation 3D, nettoyage de la structure, extraction du ligand

- VMD : Visualisation 3D, extraction du ligand et séparation de la protéine et du ligand du complexe pour créer 2 fichiers pdb (1 pour le ligand et l'autre pour la protéine)   

<ins>Logiciels pour la visualisation et préparation des structures </ins>:   


<ins>Docking moléculaire</ins> :

- AutoDock Vina : Docking rigide et flexible, prédiction des poses du ligand
- AutoDock Tools : Préparation des fichiers (récepteur + ligand)

<ins>Dynamique moléculaire (DM)</ins> :

- GROMACS : Simulation de dynamique moléculaire, calcul des trajectoires


<ins>Traitement de données et graphes : </ins> 
- Python (avec matplotlib, numpy…)


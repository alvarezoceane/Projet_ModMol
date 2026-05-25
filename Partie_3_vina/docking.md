# Docking aveugle avec AutoDock Vina

Un docking aveugle du ligand sur la protéine 3LS4 a été réalisé à l’aide du logiciel AutoDock Vina afin de prédire les sites potentiels de fixation du ligand.

Aucun site actif n’étant connu au préalable, un docking aveugle a été effectué en englobant l’ensemble de la protéine dans la grille de recherche . Cette approche permet d’explorer toute la surface de la protéine mais augmente le temps de calcul.

## Préparation des fichiers

Le docking nécessite :

- les fichiers `.pdbqt` du ligand et de la protéine ;
- un fichier de configuration `vina.conf` contenant :
  - les coordonnées de la grille ;
  - les dimensions de recherche ;
  - les fichiers d’entrée/sortie ;
  - l’exhaustivité de recherche.

Deux valeurs d’exhaustivité ont été testées :

- `16` (valeur par défaut) ;
- `32` (recherche plus approfondie).

## Lancement du docking

```bash
vina --config vina.conf --out docked1.pdbqt --log vina.log --cpu 4
```

Le fichier `docked1.pdbqt` contient les 20 meilleures poses prédites du ligand tandis que `vina.log` résume les affinités énergétiques associées.

Les poses individuelles ont ensuite été extraites avec :

```bash
vina_split --input docked.pdbqt
```

## Visualisation des résultats

Les résultats ont été visualisés avec le logiciel PyMol.

La majorité des poses obtenues se regroupent autour du site de liaison attendu du ligand, ce qui indique une bonne prédiction du site de fixation par AutoDock Vina.

L’augmentation de l’exhaustivité à `32` n’a pas modifié significativement les sites prédits mais a permis d’obtenir davantage de poses énergétiquement favorables.

---

# Docking flexible

Le docking flexible permet de prendre en compte les changements de conformation du ligand et/ou du récepteur pendant la simulation.

Lors de la préparation du ligand en fichier `.pdbqt`, plusieurs liaisons rotatables ont été autorisées afin de permettre certaines rotations du ligand.

Cependant, le docking flexible complet n’a pas été réalisé en raison du coût computationnel et du temps de calcul beaucoup plus importants.

---

# Affinité ligand–protéine

La pose du docking ayant eu la meilleure affinité est la première avec un ΔG = −10,7 kcal/mol. 
Cette énergie libre de Gibbs révèle que le mécanisme de fixation est exergonique. 

La constante de fixation Kd a été calculée :
- ΔG = −10,7 kcal/mol
- Température biologique : T = 310 K
- Constante des gaz parfaits : R = 8.314 J·mol⁻¹·K⁻¹ = 8.314 x 103· kJ·mol⁻¹·K⁻¹

*Calcul du Kd :*

Kd​=eR⋅TΔG​ ⇔ Kd​=e1,987⋅298,15−10700​ = e−18,06

Kd​≈1,43⋅10−8 M ⇔ Kd ≈ 14,3⋅10−9 nM	

Le résultat du Kd met en exergue une forte affinité entre le ligand et le site de fixation de la protéine.

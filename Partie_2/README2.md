# Préparation de la protéine pour le *docking* aveugle 







# Préparation du ligand pour le *docking* 

À l’aide du logiciel AutoDockTools, le fichier `ligand.pdb` obtenu avec PyMol a été converti en fichier `ligand.pdbqt`.

Ce format contient notamment les informations nécessaires au docking, telles que :
- les charges atomiques ;
- les types atomiques ;
- les liaisons rotatables du ligand.

L’analyse du ligand a permis d’identifier 4 liaisons rotatables. Ces rotations pourront être explorées par AutoDock Vina pendant le docking afin de tester différentes conformations du ligand lors de son interaction avec la protéine.

# Logiciels utilisés 

- AutoDockTools 


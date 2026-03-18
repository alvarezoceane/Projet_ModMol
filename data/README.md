# Informations générales
lien : https://www.rcsb.org/structure/3LS4


gmx rms -h

Récupérer ligand et protéine séparément :

1. aller sur VMD
2. VDM Main ->. File -> New Molecule -> Browse -> OK
3. Sélectionner ligand : Graphics -> Representation -> mettre "resname TCI" dans Selected Atoms -> Create rep (duplique la sélection)
4. sélectionner tout sauf le lignad(protein) : dans une des nouvelles sélection mettre "all and not resname TCI" dans Selected Atoms
5. revenir dans VMD Main -> click droit sur la molécule -> Save Coordinates.. -> Préciser Selected Atoms -> "all and not resname TCI" ou "resname TCI"
6. Save.. -> nommer le fichier
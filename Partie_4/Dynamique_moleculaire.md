simuler la dynamique moléculaire (DM) sur le complexe issu du docking

--> Essayez d'obtenir une trajectoire de plusieurs ns. Il n'y aura pas de pénalisation pour les trajectoires moins longues, mais la qualité de résultats sera douteuse.


# Mise en place du système pour la Dynamique Moléculaire

Les résultats obtenus grâce à la procédure du docking doivent être validés. Ceci consiste en
observation du comportement du complexe récepteur/ligand pendant quelque temps, d'habitude
pendant plusieurs dizaines de nanosecondes. Si le ligand reste fermement lié avec le récepteur, alors
on considère ce complexe comme stable, ce qui témoigne de la validité de ce résultat. Cependant, il
arrive parfois que le ligand se détache rapidement du récepteur, sort du site de liaison et part vers le
solvant. Dans ce cas on conclut que le système n'est pas stable.

NOTE : Il faut souligner le fait que le détachement du ligand n'est pas surprenant en soi. En fait,
l'affinité d'un ligand détermine le temps de vie du ligand au sein du site de liaison. Donnée comme la
constante de dissociation Kd, cette valeur est typiquement millimolaire pour un ligand "faible" (ou
"mauvais"), et nanomolaire pour un ligand fort (ou "bon"). Si cette valeur est minuscule (e.g. nM), ça
veut dire que la concentration du ligand au dehors du récepteur est faible, donc le ligand se détache
difficilement, et par conséquent son temps de vie dans le récepteur est long. Malheureusement, il est
difficile de trouver une corrélation entre le temps de vie mesuré et celui trouvé par la simulation
numérique. Dans un système observé in vivo les conditions expérimentales sont beaucoup plus
complexes que celles modélisées, d'où la disparité qui rend les résultats difficilement interprétables.

Pour cette raison, en pratique, on valide la stabilité d'un complexe si celui ne se dissocie pas pendant
plusieurs dizaines de nanosecondes. Mais en même temps on observe le comportement du ligand
pour connaitre sa mobilité au sein du site de liaison avant le détachement éventuel. Aussi, il est
important de suivre les contacts atomiques entre les deux molécules. Ce sont donc tous ces facteurs
qui déterminent la conclusion concernant la stabilité du complexe.
La préparation du système pour la dynamique moléculaire dépend du logiciel dont on va se servir.
Dans cet exercice nous allons utiliser Gromacs, qui est une des références connues dans ce domaine.

Il n'est pas le plus simple à utiliser, et il n'y a pas d'interface graphique, mais il est gratuit, et sa version
binaire précompilée est disponible dans toutes les distributions Linux.

Dans ce qui suit nous allons discuter les détails concernant :
- la préparation du récepteur à la dynamique moléculaire
- la préparation du ligand
- la création du système de départ pour la simulation
- minimisation initiale d'énergie
- création d'une trajectoire de la dynamique moléculaire

Finalement, nous allons voir comment visualiser et analyser les données générées par le calcul.


# Préparation du récepteur

Il y a plusieurs étapes dans la préparation du récepteur pour la simulation de la dynamique
moléculaire. Essentiellement, il faut éditer le fichier PDB initial du récepteur :


► Vérifiez s'il y a des résidus manquants ("gaps") dans la séquence primaire. Ce n'était pas critique
pour le docking, mais n'est pas acceptable dans la simulation DM. Cherchez les mots-clés "MISSING
RESIDUES" dans les commentaires du fichier PDB téléchargé du site RCSB.

Ici en cherchant "MISSING RESIDUE" dans le fichier "docked.pdbqt" pas de résultats

► Cherchez les résidus avec les chaines latérales qui apparaissent avec deux ou plusieurs
emplacements alternatifs. On l'a déjà mentionné auparavant (voir page 4) ; il faudra les enlever tous
sauf un, sinon on n'aura les atomes en double et le programme ne l'apprécie pas. Le choix peut être
dicté par le taux d'occupation, donné dans le fichier PDB. Sélectionnez l'emplacement avec le taux
d'occupation le plus élevé et enlevez les autres.

- *NOTE* : il faut "nettoyer" le fichier du récepteur en s'assurant qu'il n'y pas des atomes en double (ce
qui peut arriver si une chaine latérale est mobile et occupe plus qu'une position). Ici, on a ce problème
avec Ser164 (ASER, BSER). Choisissez un seul jeu d'atomes (A ou B) et enlevez le reste.

Comment faire? --> regarder la partie section REMARK du pdb initial et voir si il y est mentionné des atomes en doubles --> ici ne semble pas etre le cas

► Vérifiez l'existence de ponts disulfures dans le récepteur. Ils stabilisent la structure et leur absence
pendant la simulation peut conduire à une certaine instabilité structurale. On peut le faire facilement
avec Pymol :

![nombre de ponts dissulfures : ](image.png)

on retrouve 5 ponts dissulfures dans notre protéine entre

![cf.](image-1.png)

![cf.](image-2.png)


- Cys 215 - Cys 219
- Cys 135 - Cys 195
- Cys 144 - Cys 199
- Cys 95 - Cys 22
- Cys 23 - Cys 89

<br>

# Préparation du ligand

Les logiciels de la modélisation moléculaire, comme Gromacs, NAMD, CHARMM, Amber, etc. viennent avec les bibliothèques des topologies créées pour les molécules fréquemment modélisées, comme les protéines, les acides nucléiques, les lipides ou les sucres. Mais les petites molécules organiques, auxquelles appartient notre ligand, n'y sont pas inclues. Par conséquent, il faut créer eurs topologies par nos soins. Par topologie on comprend la description complète de la molécule, c'est-à-dire les coordonnées atomiques, les types d'atomes, leurs charges partielles, les constantes de force pour toutes types d'interactions, etc. Ce n'est pas une tâche triviale et c'est pour cette raison que beaucoup de logiciels de ce type possèdent les outils qui servent à la création des topologies moléculaires. Malheureusement, Gromacs n'en n'est pas équipé. Par conséquent, il faut aller chercher des outils tiers pour trouver une solution à ce problème.

Il y a plusieurs serveurs Web qui fournissent les topologies des ligands. Mais il faut faire attention parce que les sorties sont adaptées aux champs de force spécifiques. Par exemple, CHARMM-GUI (https://www.charmm-gui.org), CGenFF (https://mackerell.umaryland.edu/~kenno/cgenff) et SwissParam (http://swissparam.ch) génèrent les paramètres pour le champ de force CHARMM,
tandis que LigParGen (http://zarbi.chem.yale.edu/ligpargen) génère les paramètres pour le champ de force OPLS-AA. Ici, nous allons nous servir du site LigParGen, qui est le plus facile à utiliser.

NOTE : le site SwissParam est aussi facile à utiliser, mais il a besoin du fichier MOL2 à l'entrée, au lieu de PDB. On peut le générer avec obabel à partir du fichier PDB (par exempe avec la commande :


"obabel –ipdb ligand.pdb –omol2 –O ligand.mol2"). Dans les résultats il manque le fichier GRO (voir ci-dessous) mais on peut le générer avec obabel à partir du fichier PDB fourni dans l'archive ZIP avec les résultats (exemple : "obabel –ipdb ligand.pdb –ogro –O ligand.gro").

Pour commencer le travail, il faut revenir à la structure corrigée du ligand (voir la page 11). Il y a une charge positive sur NH3+ et deux charges négatives des groupes COO- et PO3H-, d'où la charge totale de la molécule -1. Connectez-vous au site LigParGen et sélectionnez le fichier avec cette structure dans le champ d'entrée. Puis, spécifiez la charge de la molécule (-1). Cliquez sur "Submit Molecule" et attendez la fin du calcul.

![cf.](image-3.png)

ici la charge totale de la molécule est de 0 (https://www.rcsb.org/ligand/TCI)

on peut faire avec le format SMILE :

CCCCCC1=CC(=C2[C@@H]3C=C(C)CC[C@H]3C(C)(C)OC2=C1)O

mais pas idéal

Pour obtenir le bon bon fichier de structure PDB compatible avec LigParGen :

1. ajout des hydrogènes dans la srtucture du ligand (indispensable): 
    ```
    obabel ligand.pdb -O ligand_h.pdb -h
    ```
2. ouverture de ligand_h.pdb sur VMD et enregistrement d'un nouveau fichier PDB depuis VMD -> ligand_vmd.pdb ; il aura la structure compatible avec LigParGen

Quand la tâche est finie, le programme offre un jeu de fichiers pour le téléchargement. Notre choix va se porter sur les deux fichiers qui sont créés pour Gromacs, avec les extensions "gro" et "top" (à retrouver dans results_vdm_ligpargen/).



Téléchargez-les (le fichier sous le bouton TOP a l'extension "itp"). Examinez ces fichiers. Le fichier "gro" contient les coordonnées atomiques de la molécule en format Gromacs. Notez bien que la deuxième ligne de ce fichier montre le nombre d'atomes dans la molécule. Le fichier "itp" contient la topologie proprement dite. Notez bien que sous l'entête "Name" on voit le nom du ligand ("AT1") sous lequel il sera identifié par Gromacs.

Nous sommes maintenant prêts à travailler avec le logiciel Gromacs. Les commandes commencent toujours par "gmx", suivi par le nom de l'opération à réaliser, et par les options. Elles seront détaillées ci-dessous.

*NOTE* : dans les versions plus récentes de Gromacs c'est le programme "gmx_mpi" qui remplace "gmx". Mais la description des options ci-dessous reste intacte.

En premier temps nous allons générer les fichiers qui concernent la protéine. Tapez la commande suivante :

Les options suivantes sont utilisées :
- "-f" (file) sélectionne le fichier du récepteur
- "-o" (output) spécifie le nom du fichier de sortie et son format (gro, pdb...)
- "-p" (parameters) donne le nom du fichier de topologie qui sera créé
- "-ignh" (ignore H) dit au programme d'ignorer les protons (ils seront insérés ultérieurement)
- "-ss" (disulfide bonds) évoque le mode interactif pour la création des ponts disulfures

Le programme requiert l'interaction de l'utilisateur. Il demande le choix du champ de force (sélectionnez OPLS-AA pour LigParGen, CHARMM pour SwissParam), le modèle de l'eau (choisissez TIP3P), puis il demande s'il faut lier les deux Cystéines : #206 et #261. Répondez "y(es)".


```bash
$gmx pdb2gmx -f protein.pdb -o protein_proc.gro -p topol.top -ignh -ss
                     :-) GROMACS - gmx pdb2gmx, 2026.1 (-:

Executable:   /home/holmiere/gmx_install/bin/gmx
Data prefix:  /home/holmiere/gmx_install
Working dir:  /home/holmiere/Desktop/M/Semestre_2/modmol
Command line:
  gmx pdb2gmx -f protein.pdb -o protein_proc.gro -p topol.top -ignh -ss

Note that more recent versions of the CHARMM force field may be downloaded from
http://mackerell.umaryland.edu/charmm_ff.shtml#gromacs.

Select the Force Field:

From '/home/holmiere/gmx_install/share/gromacs/top':

 1: AMBER03 protein, nucleic AMBER94 (Duan et al., J. Comp. Chem. 24, 1999-2012, 2003)

 2: AMBER14SB protein (Maier, J. A. et al. JCTC 11, 3696–3713, 2015 / Miletic, V. et al. ChemRxiv, 2026)

 3: AMBER19SB protein (Tian, C. et al. JCTC 16, 528–552, 2020 / Miletic, V. et al. ChemRxiv, 2026)

 4: AMBER94 force field (Cornell et al., JACS 117, 5179-5197, 1995)

 5: AMBER96 protein, nucleic AMBER94 (Kollman et al., Acc. Chem. Res. 29, 461-469, 1996)

 6: AMBER99 protein, nucleic AMBER94 (Wang et al., J. Comp. Chem. 21, 1049-1074, 2000)

 7: AMBER99SB protein, nucleic AMBER94 (Hornak et al., Proteins 65, 712-725, 2006)

 8: AMBER99SB-ILDN protein, nucleic AMBER94 (Lindorff-Larsen et al., Proteins 78, 1950-58, 2010)

 9: AMBERGS force field (Garcia & Sanbonmatsu, PNAS 99, 2782-2787, 2002)

10: CHARMM27 all-atom force field (CHARM22 plus CMAP for proteins)

11: GROMOS96 43a1 force field

12: GROMOS96 43a2 force field (improved alkane dihedrals)

13: GROMOS96 45a3 force field (Schuler JCC 2001 22 1205)

14: GROMOS96 53a5 force field (JCC 2004 vol 25 pag 1656)

15: GROMOS96 53a6 force field (JCC 2004 vol 25 pag 1656)

16: GROMOS96 54a7 force field (Eur. Biophys. J. (2011), 40,, 843-856, DOI: 10.1007/s00249-011-0700-9)

17: OPLS-AA/L all-atom force field (2001 aminoacid dihedrals)

$17

Using the Oplsaa force field in directory oplsaa.ff
Opening force field file /home/holmiere/gmx_install/share/gromacs/top/oplsaa.ff/watermodels.dat

Select the Water Model:

 1: TIP4P  TIP 4-point, recommended

 2: TIP4PEW TIP 4-point with Ewald

 3: TIP3P  TIP 3-point

 4: TIP5P  TIP 5-point (see https://gitlab.com/gromacs/gromacs/-/issues/1348 for issues)

 5: TIP5P  TIP 5-point improved for Ewald sums

 6: SPC    simple point charge

 7: SPC/E  extended simple point charge

 8: None

$3

going to rename oplsaa.ff/aminoacids.r2b
Opening force field file /home/holmiere/gmx_install/share/gromacs/top/oplsaa.ff/aminoacids.r2b
Reading protein.pdb...
Read '', 3302 atoms

Analyzing pdb file
Splitting chemical chains based on TER records or chain id changing.

There are 2 chains and 0 blocks of water and 434 residues with 3302 atoms

  chain  #res #atoms

  1 'L'   215   1644  

  2 'H'   219   1658  

there were 0 atoms with zero occupancy and 48 atoms with          occupancy unequal to one (out of 3302 atoms). Check your pdb file.
there were 0 atoms with zero occupancy and 48 atoms with          occupancy unequal to one (out of 3302 atoms). Check your pdb file.
Opening force field file /home/holmiere/gmx_install/share/gromacs/top/oplsaa.ff/atomtypes.atp

Reading residue database... (Oplsaa)
Opening force field file /home/holmiere/gmx_install/share/gromacs/top/oplsaa.ff/aminoacids.rtp

Preserving residues names by default
Opening force field file /home/holmiere/gmx_install/share/gromacs/top/oplsaa.ff/aminoacids.hdb
Opening force field file /home/holmiere/gmx_install/share/gromacs/top/oplsaa.ff/aminoacids.n.tdb
Opening force field file /home/holmiere/gmx_install/share/gromacs/top/oplsaa.ff/aminoacids.c.tdb

Processing chain 1 'L' (1644 atoms, 215 residues)
Analysing hydrogen-bonding network for automated assignment of histidine
 protonation. 341 donors and 340 acceptors were found.
There are 562 hydrogen bonds
Will use HISE for residue 35
Will use HISD for residue 190
Will use HISE for residue 199

Identified residue ASP1 as a starting terminus.

Identified residue CYS215 as a ending terminus.
9 out of 9 lines of specbond.dat converted successfully
Special Atom Distance matrix:
                   MET11   CYS23   HIS35   MET79   CYS89  CYS135  MET176
                    SD81   SG163  NE2250   SD581   SG662   SG984  SD1328
   CYS23   SG163   1.424
   HIS35  NE2250   2.272   1.135
   MET79   SD581   0.785   1.850   2.363
   CYS89   SG662   1.401   0.205   1.107   1.777
  CYS135   SG984   3.147   3.960   4.624   3.073   3.815
  MET176  SD1328   2.385   3.143   3.861   2.407   3.004   0.830
  HIS190 NE21446   4.624   5.143   5.854   4.739   5.007   1.874   2.336
  CYS195  SG1485   3.282   4.107   4.797   3.233   3.967   0.206   0.965
  HIS199 NE21516   2.063   3.228   4.014   2.021   3.128   1.412   1.058
  CYS215  SG1643   5.332   6.110   6.628   5.125   5.947   2.238   3.051
                  HIS190  CYS195  HIS199
                 NE21446  SG1485 NE21516
  CYS195  SG1485   1.736
  HIS199 NE21516   3.083   1.492
  CYS215  SG1643   2.178   2.152   3.473
Link CYS-23 SG-163 and CYS-89 SG-662 (y/n) ?y
Link CYS-135 SG-984 and CYS-195 SG-1485 (y/n) ?y
Start terminus ASP-1: NH3+
End terminus CYS-215: COO-

Checking for duplicate atoms....

Now there are 1638 atoms. Deleted 6 duplicates.

Generating any missing hydrogen atoms and/or adding termini.

Now there are 215 residues with 3217 atoms
Chain time...

Making bonds...

Number of bonds was 3255, now 3255

Generating angles, dihedrals and pairs...
Before cleaning: 8542 pairs
Before cleaning: 8627 dihedrals

Making cmap torsions...

There are 8627 dihedrals,  643 impropers, 5859 angles
          8482 pairs,     3255 bonds and     0 virtual sites

Total mass 23320.936 a.m.u.

Total charge -1.000 e

Writing topology

Processing chain 2 'H' (1658 atoms, 219 residues)
Analysing hydrogen-bonding network for automated assignment of histidine
 protonation. 344 donors and 323 acceptors were found.
There are 554 hydrogen bonds
Will use HISE for residue 168
Will use HISH for residue 203

Identified residue GLU1 as a starting terminus.

Identified residue CYS219 as a ending terminus.
9 out of 9 lines of specbond.dat converted successfully
Special Atom Distance matrix:
                   CYS22   MET34   MET82   MET92   CYS95  MET139  CYS144
                   SG149   SD251   SD657   SD731   SG762  SD1062  SG1095
   MET34   SD251   0.665
   MET82   SD657   1.315   1.724
   MET92   SD731   1.220   1.710   1.161
   CYS95   SG762   0.203   0.563   1.288   1.193
  MET139  SD1062   4.404   4.839   4.487   3.438   4.422
  CYS144  SG1095   3.639   4.224   3.359   2.614   3.693   1.804
  HIS168 NE21276   3.513   3.926   3.501   2.457   3.502   1.108   1.549
  CYS199  SG1507   3.504   4.098   3.252   2.515   3.566   1.902   0.204
  HIS203 NE21537   2.525   3.149   1.925   1.612   2.586   3.141   1.582
  CYS219  SG1657   5.866   6.434   5.442   4.774   5.907   2.548   2.246
                  HIS168  CYS199  HIS203
                 NE21276  SG1507 NE21537
  CYS199  SG1507   1.623
  HIS203 NE21537   2.405   1.470
  CYS219  SG1657   2.999   2.409   3.615
Link CYS-22 SG-149 and CYS-95 SG-762 (y/n) ?y
Link CYS-144 SG-1095 and CYS-199 SG-1507 (y/n) ?y
Start terminus GLU-1: NH3+
End terminus CYS-219: COO-

Checking for duplicate atoms....

Now there are 1640 atoms. Deleted 18 duplicates.

Generating any missing hydrogen atoms and/or adding termini.

Now there are 219 residues with 3270 atoms
Chain time...

Making bonds...

Number of bonds was 3311, now 3311

Generating angles, dihedrals and pairs...
Before cleaning: 8696 pairs
Before cleaning: 8801 dihedrals

Making cmap torsions...

There are 8801 dihedrals,  637 impropers, 5985 angles
          8639 pairs,     3311 bonds and     0 virtual sites

Total mass 23352.606 a.m.u.

Total charge 6.000 e

Writing topology

Including chain 1 in system: 3217 atoms 215 residues

Including chain 2 in system: 3270 atoms 219 residues

Now there are 6487 atoms and 434 residues

Total mass in system 46673.542 a.m.u.

Total charge in system 5.000 e

Writing coordinate file...

		--------- PLEASE NOTE ------------

You have successfully generated a topology from: protein.pdb.

The Oplsaa force field and the tip3p water model are used.

		--------- ETON ESAELP ------------

GROMACS reminds you: "It's Unacceptable That Chocolate Makes You Fat" (MI 3)

```

Lisez attentivement toute l'information donnée par le programme. Il sait détecter les erreurs ou les problèmes que nous n'avons pas encore vus. Par exemple, si le résidu Ser164 est toujours présent en
deux formes (A et B), Gromacs va nous donner une alerte.


Vers la fin de la sortie vous trouverez l'information suivante :

```bash
Total mass 46673.542 a.m.u.
Total charge 5.000 e
```

Le poids moléculaire est donc 46.7 kD et la charge totale est +5.

Pour créer le complexe récepteur/ligand il faut combiner manuellement les fichiers de ces deux molécules. C'est la plus grande faiblesse de Gromacs, puisqu'il est facile de se tromper. Faites attention à tous les détails des opérations à suivre.

1. ajouter le fichier "gro" du ligand à la fin du fichier "prot.gro". Ouvrez le fichier du récepteur dans un éditeur de texte (par exemple gedit) et allez à la dernière ligne.
Apercevez qu'elle représente la taille du système en nanomètres (1 nm = 10 Å). Insérez les coordonnées du ligand (dans le fichier "AT1.gro") avant cette dernière ligne.

**ATTENTION** : on parle bien de l'insertion des **coordonnées** du ligand, et pas d'autre chose. Quand vous examinez le fichier "gro" du ligand, la première ligne contient le texte de la description, la deuxième le nombre d'atomes, et la dernière la taille de la molécule en nm. Donc, il faut insérer le contenu de
ce fichier du ligand sans ces trois lignes. Ne laissez aucune ligne vide entre les deux molécules.

**NOTE** : vérifiez si les coordonnées atomiques du ligand sont alignées correctement (le programme les lit d'après un format spécifique ; un déplacement d'une colonne peut être fatale !).

Pour finir, revenez au début de ce fichier. La deuxième ligne montre le nombre d'atomes du récepteur sans ligand. Il faut mettre à jour ce nombre, en le remplaçant par la somme de ce nombre et du nombre d'atomes du ligand (6487 + 56 = 6543).

Ouvrez le fichier "prot.top" pour édition. En haut du fichier vous verrez la définition du champ de force (oplsaa pour LigParGen, charmm pour SwissParam) :

```
; Include forcefield parameters
#include "oplsaa.ff/forcefield.itp"
```

Juste après la ligne "#include..." ajoutez une autre instruction "include", cette fois pour le ligand :

```
#include "ligand.itp"
```

(si besoin, adapter le nom du fichier "itp" au nom que vous utilisez). Finalement, à la fin de ce fichier ajoutez l'information sur la présence d'une molécule de ligand dans le système :

```
[ molecules ]
; Compound        #mols
Protein_chain_L     1
Protein_chain_H     1
TCI                 1
```

Notez bien que le nom du ligand (ici "AT1") doit correspondre au nom qui figure dans le fichier "itp" du ligand. **Evitez d'ajouter les lignes vides à la fin**.

L'étape suivante, c'est la création d'une boite périodique au centre de laquelle on va placer le complexe :

```bash
$gmx editconf -f prot.gro -bt cubic -o box.gro -c -d 1.0
```

Les options de cette commande sont les suivantes :
- "-f" (file) sélectionne le fichier du complexe (gro, pdb...)
- "-bt" (box type) spécifie le type de la boite à créer (voir le manuel pour les détails)
- "-o" (output) spécifie le nom du fichier de sortie et son format (gro, pdb...)
- "-c" (center) placer le système au centre de la boite
- "-d" (distance) spécifie la distance (en nm) de séparation entre les parois de la boite et le système

A l'issue de cette commande le programme nous informe sur la taille et le volume de la boite périodique créée. 

```bash
Command line:
  gmx editconf -f protein.gro -bt cubic -o box.gro -c -d 1.0

Note that major changes are planned in future for editconf, to improve usability and utility.
Read 6543 atoms
Volume: 1104.78 nm^3, corresponds to roughly 497100 electrons
No velocities found
    system size :  4.963  7.017  6.725 (nm)
    diameter    :  8.068               (nm)
    center      :  3.491  0.079 -1.581 (nm)
    box vectors : 12.276 12.276  7.331 (nm)
    box angles  :  90.00  90.00  90.00 (degrees)
    box volume  :1104.78               (nm^3)
    shift       :  1.543  4.956  6.615 (nm)
new center      :  5.034  5.034  5.034 (nm)
new box vectors : 10.068 10.068 10.068 (nm)
new box angles  :  90.00  90.00  90.00 (degrees)
new box volume  :1020.61               (nm^3)

GROMACS reminds you: "Everything He Lacks, He Makes Up In Denial" (Offspring)

```

Maintenant nous pouvons ajouter du solvant dans la boite :

```bash
$gmx solvate -cp box.gro -cs -p protein.top -o boxwat.gro
```

Les options de cette commande sont les suivantes :
- "-cp" (configuration of protein) sélectionne le fichier de la boite avec le complexe (gro, pdb...)
- "-cs" (configuration of solvent) le type de l'eau (TIP3P, déjà défini à la création de prot.top)
- "-p" (parameters) spécifie le nom du fichier de topologie su système
- "-o" (output) spécifie le nom du fichier de sortie et son format (gro, pdb...)

```bash
Generating solvent configuration
Will generate new solvent configuration of 6x6x6 boxes
Solvent box contains 112359 atoms in 37453 residues
Removed 12309 solvent atoms due to solvent-solvent overlap
Removed 6057 solvent atoms due to solute-solvent overlap
Sorting configuration
Found 1 molecule type:
    SOL (   3 atoms): 31331 residues
Generated solvent containing 93993 atoms in 31331 residues
Writing generated configuration to boxwat.gro

Output configuration contains 100536 atoms in 31766 residues
Volume                 :     1020.61 (nm^3)
Density                :     1000.01 (g/l)
Number of solvent molecules:  31331   

Processing topology
Adding line for 31331 solvent molecules with resname (SOL) to topology file (protein.top)

Back Off! I just backed up protein.top to ./#protein.top.1#

GROMACS reminds you: "Big Data is like teenage sex: everyone talks about it, nobody really knows how to do it, everyone thinks everyone else is doing it, so everyone claims they are doing it..." (Dan Ariely)
```


Notez bien que le programme a ajouté les molécules du solvant au fichier "protein.top". A la fin de ce fichier le résumé du contenu est maintenant comme suit :

```bash
[ molecules ]
; Compound      #mols
Protein_chain_A   1
AT1               1
SOL 18119 ; ce nombre peut être différent chez vous !
```

La version précédente de ce fichier n'a pas été écrasée, elle a été sauvegardée comme #protein.top.1#. On peut donc revenir à une version précédente en cas d'une erreur de manip.


Notez bien que dans cet enchaînement des commandes, les fichiers de sortie d'une commande sont utilisés comme entrée de la commande suivante. Il faut donc s'assurer que les noms de ces fichiers concordent.

Le système créé n'est pas forcément optimal en ce qui concerne le placement des atomes. La structure cristallographique du récepteur peut être soumise à certaines contraintes, l'ajout du solvant peut engendrer le chevauchement des atomes, donc en général il est souhaitable de relaxer la structure avant de procéder. Pour cette raison, l'étape suivante sera la préparation du système à la minimisation d'énergie. Il nous faut alors utiliser "grompp" (gromacs preprocessor), qui sert d'habitude pour générer l'entrée pour le "moteur" de la dynamique moléculaire (mdrun). Il génère un fichier binaire avec l'extension "tpr" qui contient tous les paramètres du système :

```bash
$gmx grompp -f em.mdp -c boxwat.gro -p protein.top -o boxwat.tpr
```

Les options sont évidentes. Le fichier d'entrée, **em.mdp**, représente le protocole de la minimisation d'énergie, qui contient les lignes suivantes :

```bash
define = -DFLEX_SPC ; Use Ferguson’s Flexible water model
constraints = none
integrator = steep
dt = 0.002 ; ps !
nsteps = 500
nstlist = 10
ns_type = grid
rlist = 1.1
coulombtype = PME ; Use particle-mesh ewald
rcoulomb = 1.1
rvdw = 1.1
fourierspacing = 0.12
fourier_nx = 0
fourier_ny = 0
fourier_nz = 0
pme_order = 4
ewald_rtol = 1e-5
cutoff-scheme = Verlet
;
; Energy minimizing stuff
;
emtol = 1000.0
emstep = 0.01
```

Sans rentrer dans les détails, le protocole utilise l'algorithme de minimisation de la plus grande pente (integrator = steep) et exécutera 500 pas (nsteps) où le pas initial est de 0.01 nm (emstep). Les critères de convergence ne sont pas très serrés : il suffit que la force maximale soit moins grande que 1000
kJ/mol/nm (emtol).


Quand on examine la sortie de cette commande on réalise qu'elle n'a pas abouti. 

```bash
Command line:
  gmx grompp -f em.mdp -c boxwat.gro -p protein.top -o boxwat.tpr

Ignoring obsolete mdp entry 'ns_type'
Setting the LD random seed to -272905747

Generated 378015 of the 378015 non-bonded parameter combinations
Generating 1-4 interactions: fudge = 0.5

Generated 378015 of the 378015 1-4 parameter combinations

Excluding 3 bonded neighbours molecule type 'Protein_chain_L'

Excluding 3 bonded neighbours molecule type 'Protein_chain_H'

Excluding 3 bonded neighbours molecule type 'TCI'

Excluding 2 bonded neighbours molecule type 'SOL'

WARNING 1 [file protein.top, line 50]:
  The following macros were defined in the 'define' mdp field with the -D
  prefix, but were not used in the topology:
      FLEX_SPC
  If you haven't made a spelling error, either use the macro you defined,
  or don't define the macro


NOTE 1 [file protein.top, line 50]:
  System has non-zero total charge: 4.999900
  Total charge should normally be an integer. See
  https://manual.gromacs.org/current/user-guide/floating-point.html
  for discussion on how close it should be to an integer.




WARNING 2 [file protein.top, line 50]:
  You are using Ewald electrostatics in a system with net charge. This can
  lead to severe artifacts, such as ions moving into regions with low
  dielectric, due to the uniform background charge. We suggest to
  neutralize your system with counter ions, possibly in combination with a
  physiological salt concentration.


++++ PLEASE READ AND CITE THE FOLLOWING REFERENCE ++++
J. S. Hub, B. L. de Groot, H. Grubmüller, G. Groenhof
Quantifying Artifacts in Ewald Simulations of Inhomogeneous Systems with a Net
Charge
J. Chem. Theory Comput. (2014)
https://doi.org/10.1021/ct400626b
-------- -------- --- Thank You --- -------- --------

Analysing residue names:
There are:   434    Protein residues
There are:     1      Other residues
There are: 31331      Water residues
Analysing Protein...
Analysing residues not classified as Protein/DNA/RNA/Water and splitting into groups...
Number of degrees of freedom in T-Coupling group rest is 207612.00
The integrator does not provide a ensemble temperature, there is no system ensemble temperature

The largest distance between excluded atoms is 0.469 nm between atom 1951 and 2901
Calculating fourier grid dimensions for X Y Z
Using a fourier grid of 84x84x84, spacing 0.120 0.120 0.120

Estimate for the relative computational load of the PME mesh part: 0.20

This run will generate roughly 8 Mb of data

There was 1 NOTE

There were 2 WARNINGs

-------------------------------------------------------
Program:     gmx grompp, version 2026.1
Source file: src/gromacs/gmxpreprocess/grompp.cpp (line 2917)
```

Vers la fin il y a un message d'erreur :

```bash
Fatal error:
Too many warnings (2).
If you are sure all warnings are harmless, use the -maxwarn option.
```

En effet, plus haut dans le texte de sortie on trouve les messages suivants :

```bash
WARNING 1 [file protein.top, line 50]:
  The following macros were defined in the 'define' mdp field with the -D
  prefix, but were not used in the topology:
      FLEX_SPC
  If you haven't made a spelling error, either use the macro you defined,
  or don't define the macro


NOTE 1 [file protein.top, line 50]:
  System has non-zero total charge: 4.999900
  Total charge should normally be an integer. See
  https://manual.gromacs.org/current/user-guide/floating-point.html
  for discussion on how close it should be to an integer.


WARNING 2 [file protein.top, line 50]:
  You are using Ewald electrostatics in a system with net charge. This can
  lead to severe artifacts, such as ions moving into regions with low
  dielectric, due to the uniform background charge. We suggest to
  neutralize your system with counter ions, possibly in combination with a
  physiological salt concentration.
```

Il faut dire que si le système est neutre, alors il n'y a pas de problème et le programme génère le fichier "tpr" sans se plaindre. Mais ce n'est pas le cas ici. Souvenez-vous qu'au début, au moment du traitement du récepteur, le programme nous a dit que la charge totale de la protéine est +5. Depuis, on ne s'est pas occupé de la charge, la cajrge du lignad est neutre donc il n'y a pas de changement de la charge totale du système lignad + récepteur. La "NOTE 1" ci-dessus nous en informe, donc tout est correct.

Pour le warning 1 : dû à l'utilisation d'eau flexible (FLEX_SPC) dans fichier .mdp, mais ta topologie utilise de l'eau rigide standard.

Ici je ne sais pas si il faut de l'eau flexible mais du coup j'ai dit non

> Augmenter nsteps = 500 à nsteps = 5000 (augmenté pour être sûr de converger).


***ATTENTION*** :

renuméroter les atomes dans protein.gro pour que les atomes du ligand et du récepteur soient en continu.

Par contre, c'est le "WARNING 2" qui est à l'origine de l'erreur fatale de la dernière commande. La charge du système doit être neutralisée avant de lancer la simulation de la dynamique moléculaire, pour des raisons explicitées ci-dessus. Par conséquent, nous allons ajouter au système le nombre correspondant des ions (soit Na+ soit Cl-), qui vont garantir la neutralité du système dans la boite périodique.


Pour ajouter des ions il nous faut quand même le fichier "tpr" d'entrée et il n'a pas été généré à cause de l'erreur fatale. Donc, on va utiliser l'option "maxwarn" pour contourner les contraintes du programme et obtenir le fichier désiré :

```bash
$gmx genion -s boxwat.tpr -p protein.top -o box_ions.gro -pname NA -nname CL -neutral -conc 0.15
```
selectionner le nombre correspondant à SOL

```bash
...
Group    15 (            SOL) has 93993 elements
Group    16 (      non-Water) has  6543 elements
Select a group: 15
Selected 15: 'SOL'
Number of (3-atomic) solvent molecules: 31331

Processing topology
Replacing 189 solute molecules in topology file (protein.top)  by 92 NA and 97 CL ions.
```

Cette fois le lancement se termine sans erreurs, nous avons généré le fichier boxwat.tpr et le système est neutralisé.

Les options :
- "-s" (system) spécifie le nom du fichier du système à neutraliser
- "-o" (output) le nom du fichier de sortie
- "-nname" (negative name) le nom d'ion négatif à utiliser
- "-nn" (negative number) le nombre d'ions négatifs à utiliser
- "-conc 0.15" : ajoute une concentration physiologique de sel (NaCl), ce qui est plus réaliste pour une protéine.

Les ions peuvent être négatifs (n), comme dans notre exemple, ou positifs (p). Leur noms et nombres sont données par les options "-nname CL", "-pname NA", "-nn X" et "-np Y".

Le programme demande de choisir le groupe des atomes auquel les ions seront ajoutés. Sélectionnez le groupe SOL.

Il faut mettre à jour le fichier "prot.top". Ouvrez-le dans un éditeur et allez à la fin. Ajoutez les ions et leur nombre, et aussi actualisez le nombre de molécules de l'eau (chaque ion remplace une molécule d'eau, donc il faut soustraire le nombre d'ions du nombre de molécules SOL). Comme ça :

```bash
[ molecules ]
; Compound        #mols
Protein_chain_L     1
Protein_chain_H     1
TCI                 1
SOL         30953
NA               92
CL               97
```


## Minimisation du système

Nous sommes prêts à faire la minimisation du système :

```bash
$gmx grompp -f em.mdp -c box_ions.gro -p protein.top -o sys_em.tpr -maxwarn 2
$gmx mdrun -s sys_em.tpr -o sys_em.trr -c sys_min.gro -g em.log -e em.edr -v
```

***ATTENTION*** : avant de lancer la deuxième de ces commandes, lisez la NOTE ci-dessous. Elle donne les options additionnelles de "mdrun", qui peuvent être très utiles !

La première ligne génère le fichier binaire "sys_em.tpr" qui contient tous les paramètres pour "mdrun". Les options devraient être déjà claires. La deuxième ligne utilise ce fichier pour produire le fichier de sortie "sys_em.trr", qui contient les images du système en cours de la minimisation. La structure optimale du système sera dans le fichier "sys_min.gro". Le fichier de log peut être obtenu grâce à l'option "-g". L'option "-e" permet de sauvegarder les résultats du calcul d'énergie du système pour chaque itération du calcul. Le contenu de ce fichier de sortie (ici "em.edr") peut être visualisé après la conversion vers une forme textuelle (voir le paragraphe sur l'analyse de résultats).

**NOTE** : Le lancement de "mdrun" peut être chronophage, en fonction de la puissance de la machine. Ce n'est pas critique pour la minimisation, mais c'est certainement le cas pour la simulation de la dynamique moléculaire. Ce qui veut dire que le terminal sera occupé par cette tâche et on ne pourra pas faire autre chose. Pour y remédier ajoutez à la fin de la ligne de commande "&> out.log &", ce qui met l'exécution du programme en arrière-plan (&) et redirige la sortie (&>) vers le fichier out.log. (c'est la syntaxe valide pour le shell bash). Le terminal sera libre. Vous pourrez suivre le progrès de la minimisation en tapant la commande "tail –f em.log". Et encore une chose : on peut choisir le nombre de processeurs pour exécuter cette tâche en ajoutant les options suivantes : "-nb cpu" pour faire le calcul sur les CPU, "-nt X" pour faire le calcul sur X cœurs, et "-pin on" pour attacher les processus aux cœurs sélectionnés. Et si vous avez une ou plusieurs cartes graphiques GPU, remplacez l'option "-nb cpu" par "-nb gpu" et "-gpu_id 'X,Y' " pour exécuter la tâche sur les cartes GPU avec les identificateurs X et Y.

Après la minimisation, on peut examiner la sortie du programme. Vers la fin on voit :

```bash
Steepest Descents converged to Fmax < 1000 in 2031 steps
Potential Energy  = -1.6472276e+06
Maximum force     =  9.9867261e+02 on atom 3844
Norm of force     =  1.1648002e+01
```

On n'a pas atteint le critère de convergence, mais à cette étape ce n'est pas très grave (on peut augmenter le nombre des itérations). Dans le fichier "em.log", on trouve proche du début :

```bash
Steepest Descents:
   Energies (kJ/mol)
           Bond          Angle    Proper Dih. Ryckaert-Bell. Per. Imp. Dih.
    3.05383e+04    3.57659e+03    4.23524e+01    6.12984e+03    7.41441e-01
          LJ-14     Coulomb-14        LJ (SR)   Coulomb (SR)   Coul. recip.
    1.28374e+04    4.72255e+04    6.69950e+05   -1.57878e+06    5.92597e+04
      Potential Pressure (bar)
   -7.49217e+05    5.57591e+04
```

L'énergie initiale était -7.49217e+05, finale -1.6472276e+06, donc quand même on a gagné beaucoup !

# Simulation de la Dynamique Moléculaire

Le système minimisé dans le fichier "sys_min.gro" est pris comme le point de départ de la simulation de la DM. Le préprocesseur "grompp" l'utilise, ainsi que le protocole "em.mdp", pour générer le fichier "sys_em.tpr". Ensuite, "mdrun" crée la trajectoire de la dynamique moléculaire dans le fichier "sys_em.trr". Ce lancement risque de durer longtemps, donc pensez à la ***NOTE*** ci-dessus pour ajouter les options CPU/GPU à la fin de la deuxième ligne de commande :

```bash
gmx grompp -f em.mdp -c sys_min.gro -p protein.top -o sys_em_final.tpr -maxwarn 2
gmx mdrun -s sys_em_final.tpr -o sys_em.trr -c sys_em_final.gro -g em_final.log -e em_final.edr -v
```

Le temps d'exécution dépend de la taille du système étudié, de la longueur de la trajectoire souhaitée et des ressources consacrées à la tâche. Par exemple, sur 8 cœurs Xeon Silver 4210 @2.20 GHz le programme a besoin de 26m pour calculer la trajectoire de 100 ps avec l'efficacité de 99.8% par CPU.

Ceci donne la vitesse de calcul de 5.5 ns par jour. Sur 16 cœurs le programme a besoin de 14m pour la même trajectoire, ce qui donne la vitesse de calcul de 10.4 ns par jour. Sur 32 cœurs le programme fini après 13m, avec la vitesse de 11.3 ns par jour.

Ces résultats sont présentés en forme graphique ci-dessous. Le gain n'est pas linéaire au-delà de 16 CPUs, parce que quand le nombre de cœurs augmente, le temps nécessaire pour la communication et synchronisation entre eux rend le calcul moins efficace. Si on utilise une carte graphique GPU, le calcul est accéléré par facteur 5-6. **Dans votre cas utilisez simplement les CPU disponibles** (on peut obtenir le nombre de cœurs en tapant la commande : "cat /proc/cpuinfo | grep processor | wc -l ").

Le fichier "em.log" contient toute l'information sur le déroulement du calcul. Vers la fin on trouve le résumé pour le dernier pas :

```bash
           Step           Time
           2030     2030.00000

   Energies (kJ/mol)
           Bond          Angle    Proper Dih. Ryckaert-Bell. Per. Imp. Dih.
    8.65804e+02    3.45357e+03    1.85077e+02    4.89931e+03    6.22157e-01
          LJ-14     Coulomb-14        LJ (SR)   Coulomb (SR)   Coul. recip.
    7.81807e+03    4.81518e+04    2.20857e+05   -1.93990e+06    6.31437e+03
      Potential Pressure (bar)
   -1.64736e+06    1.83123e+04
```

Le lancement de la dynamique moléculaire pendant 100 ps a permis de se rendre compte de la vitesse de calcul, mais ça ne suffit aucunement pour vérifier la stabilité du complexe. Comme on a remarqué déjà sur la page 27, pour ça il faudrait plusieurs dizaines de ns. Vous pouvez estimer le temps nécessaire pour réaliser cette tâche. Si on veut, par exemple, avoir une trajectoire qui couvre 50 ns, il faudra alors patienter 5 jours en lançant le calcul sur la machine décrite ci-dessus. Les ordinateurs dont nous disposons sont probablement moins puissants, donc il faudra faire un compromis. Disons que dans le cadre de cet exercice nous allons générer une trajectoire de 1 ns. Si vous ajouter le signe "&" (voir la note de la page 29) à la fin de la dernière ligne de commande, vous pouvez vous déconnecter et revenir pour la séance prochaine pour examiner les résultats du calcul.


## Analyse des résultats

La première chose qu'on a envie de faire c'est de visualiser la **trajectoire**. Gromacs offre une telle option, via les mots-clés "gmx view", mais ça marche seulement si Gromacs a été compilé avec l'option "X-windows", et l'affichage est assez rudimentaire. Nous allons utiliser un autre logiciel, VMD, qui a été développé spécifiquement pour traiter les trajectoires de sources diverses.

Avant tout, il faudra soumettre la trajectoire (le dernier fichier de sortie, "sys_em.trr") à un traitement qui facilite sa visualisation. Le problème fréquemment vu est la mobilité des molécules, qui diffusent rapidement et sortent par une des parois de la boite périodique. En pratique, à cause de la périodicité, quand une molécule sorte d'un côté, elle rentre du côté opposé. Mais ça conduit à un effet peu agréable, où les atomes d'une molécule peuvent être aperçus de deux côtés de la boite en même temps. Cet effet est un artefact de la visualisation et non du calcul, mais il vaut mieux s'en débarrasser. Ceci est possible grâce à la procédure de "imaging", où les atomes sont "reflétés" (comme dans un miroir) vers l'intérieur de la boite. Tapez la commande suivante :

```bash
$gmx trjconv -f sys_em.trr -s sys_em.tpr -o sys_em_nojump.trr -pbc mol -center
```

où "trjconv" signifie "trajectory conversion", et les options suivantes ont été spécifiées:
- "-f" pour donner le nom de la trajectoire à traiter
- "-s" pour nommer le fichier contenant la description du système
- "-o" pour définir le nom du fichier de sortie (trajectoire modifiée)
- "-pbc mol", pour mettre le centre de masse de molécules dans la boite périodique
- "-center" pour centrer tout le système dans la boite

Le programme demande de choisir deux groupes d'atomes sur lesquels cette commande va agir : le groupe pour centrage des molécules et le groupe pour la sortie . Sélectionnez la protéine pour le premier et tout le système pour le deuxième.


```bash
Note that major changes are planned in future for trjconv, to improve usability and utility.
Will write trr: Trajectory in portable xdr format
Reading file sys_em.tpr, VERSION 2026.1 (single precision)
Reading file sys_em.tpr, VERSION 2026.1 (single precision)
Select group for centering
Group     0 (         System) has 100158 elements
Group     1 (        Protein) has  6487 elements
Group     2 (      Protein-H) has  3278 elements
Group     3 (        C-alpha) has   434 elements
Group     4 (       Backbone) has  1302 elements
Group     5 (      MainChain) has  1738 elements
Group     6 (   MainChain+Cb) has  2140 elements
Group     7 (    MainChain+H) has  2151 elements
Group     8 (      SideChain) has  4336 elements
Group     9 (    SideChain-H) has  1540 elements
Group    10 (    Prot-Masses) has  6487 elements
Group    11 (    non-Protein) has 93671 elements
Group    12 (          Other) has    56 elements
Group    13 (            TCI) has    56 elements
Group    14 (             NA) has    92 elements
Group    15 (             CL) has    97 elements
Group    16 (          Water) has 93426 elements
Group    17 (            SOL) has 93426 elements
Group    18 (      non-Water) has  6732 elements
Group    19 (            Ion) has   189 elements
Group    20 ( Water_and_ions) has 93615 elements
Select a group: 1
Selected 1: 'Protein'
Select group for output
Group     0 (         System) has 100158 elements
Group     1 (        Protein) has  6487 elements
Group     2 (      Protein-H) has  3278 elements
Group     3 (        C-alpha) has   434 elements
Group     4 (       Backbone) has  1302 elements
Group     5 (      MainChain) has  1738 elements
Group     6 (   MainChain+Cb) has  2140 elements
Group     7 (    MainChain+H) has  2151 elements
Group     8 (      SideChain) has  4336 elements
Group     9 (    SideChain-H) has  1540 elements
Group    10 (    Prot-Masses) has  6487 elements
Group    11 (    non-Protein) has 93671 elements
Group    12 (          Other) has    56 elements
Group    13 (            TCI) has    56 elements
Group    14 (             NA) has    92 elements
Group    15 (             CL) has    97 elements
Group    16 (          Water) has 93426 elements
Group    17 (            SOL) has 93426 elements
Group    18 (      non-Water) has  6732 elements
Group    19 (            Ion) has   189 elements
Group    20 ( Water_and_ions) has 93615 elements
Select a group: 11
Selected 11: 'non-Protein'
trr version: GMX_trn_file (single precision)
Last frame          0 time    1.000   
 ->  frame      0 time    1.000      
Last written: frame      0 time    1.000
```

La visualisation requiert deux fichiers :
- "sys_md.gro" qui est l'image du système à la fin de la simulation de la DM (sortie de "mdrun")
- "sys_md_nojump.trr" qui est la trajectoire convertie avec "trjconv"

Lancez le programme VMD. Ouvrez le fichier vie menu "File -> New Molecule -> Browse".

Sélectionnez le fichier "sys_md.gro". Notez que le programme reconnait automatiquement le type du fichier et l'écrit dans le champ à gauche du bouton "Load" (voir l'image ci-dessous à gauche).

Cliquez sur "Load", mais ne fermez pas encore cette fenêtre, parce que nous allons ajouter à cette structure la trajectoire qui y est associée. Cliquez encore une fois sur "Browse", et cette fois sélectionnez le fichier "sys_md_nojump.trr". Son type est aussi reconnu (voir l'image ci-dessous à droite). Cliquez sur "Load" et observer le chargement de la trajectoire dans la fenêtre graphique.
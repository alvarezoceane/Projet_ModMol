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

1- ajout des hydrogènes dans la srtucture du ligand (indispensable): 
    ```
    obabel ligand.pdb -O ligand_h.pdb -h
    ```
2- ouverture de ligand_h.pdb sur VMD et enregistrement d'un nouveau fichier PDB depuis VMD -> ligand_vmd.pdb ; il aura la structure compatible avec LigParGen

Quand la tâche est finie, le programme offre un jeu de fichiers pour le téléchargement. Notre choix va se porter sur les deux fichiers qui sont créés pour Gromacs, avec les extensions "gro" et "top" (à retrouver dans results_vdm_ligpargen/).



Téléchargez-les (le fichier sous le bouton TOP a l'extension "itp"). Examinez ces fichiers. Le fichier "gro" contient les coordonnées atomiques de la molécule en format Gromacs. Notez bien que la deuxième ligne de ce fichier montre le nombre d'atomes dans la molécule. Le fichier "itp" contient la topologie proprement dite. Notez bien que sous l'entête "Name" on voit le nom du ligand ("AT1") sous lequel il sera identifié par Gromacs.

Nous sommes maintenant prêts à travailler avec le logiciel Gromacs. Les commandes commencent toujours par "gmx", suivi par le nom de l'opération à réaliser, et par les options. Elles seront détaillées ci-dessous.

*NOTE* : dans les versions plus récentes de Gromacs c'est le programme "gmx_mpi" qui remplace "gmx". Mais la description des options ci-dessous reste intacte.
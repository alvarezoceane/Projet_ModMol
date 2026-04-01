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
General approach for code repository
==============================================

This repository contains all source code and scripts needed to compile the Canadian Atmospheric Model (CanAM) developed at the Canadian Centre for Climate Modelling and Analysis (CCCma).  The repository has been initially populated using source code for GCM18/CanAM4.3 (internal/external numbering).  

NOTE 1:  Data files should not be included in git, especially binary files, since they bloat the repository making it difficult to use efficiently.  These files need to maintained outside of git with the exact approach to be discussed.

NOTE 2: For the compilation it is required that the directory structure NOT be changed, i.e., everything should exist under 'lsmod' or 'lssub'.

NOTE 3: Diagnostics for the AGCM and any overlapping routines are held in a separate respository (CanDIAG).  To use CanAM one must also pull down that respository.

Git specific information
=============================================

The branching structure to maintain this group of codes is suggested as follows.

1. The "master" branch will contain all codes that are deemed good enough for use in projects.  This will be frozen and tagged periodically.
2. The "develop" branch will be the starting point for developments (new or updates).
3. Appropriately names branches will be made from "develop" as needed to modify or add new codes.  It is suggested we use meaningful branch names to make it easier to identify them.

The "master" and "develop" branch will only be touched by the project maintainer who will periodically merge and "freeze" the codes.  Each freeze of the codes will be provided an unique tag, e.g., CanAM5.0, which will allow us to more easily identify and extract the codes in the future.  If everyone provides scripts/makefiles to perform the file conversion it sould be fairly straightforward to regenerate the forcing files.

NOTE: No one other than the project maintainer is allowed to modify the master and develop branch.  New branches should only be created from the develop branch.

After each freeze of the code on the master the "develop" branch will be updated and people can create new branches from "develop" for their specific application.

NOTE: No one other than the project maintainer should merge their branches back onto the "develop" branch.  Instead they should use gitlab, or if it is broken an email, to send a request for a branch merge to the project maintainer. They will first test the new, or updated, conversion code and if it passes perform the merge.
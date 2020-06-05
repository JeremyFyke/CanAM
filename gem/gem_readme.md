# Running CanAM_GEM from the CanESM version control system

## Latest updates

Last updated: CW, 2020/05/27


````
-documentation updated for doing a CanAM_GEM run from the CanESM super-repo
-work needs to be done to get GEM working with latest cccma physics (CanAM5)
-cccbase directory is NOT to be used, but kept initially here for reference during the install. Instead ../physics directory should be used in place of cccbase.
````

## Introduction

This document describes the basic steps required to run CanAM_GEM under version control in the CanESM super-repo. 
 
Note that the files needed for the maestro suite are included as a subdirectory. Yanjun's gem4.setup script needs to be updated to pull from the super-repo, and set up maestro where/as expected by GEM.


## Setting up a run (full instructions)

### One-time setup

If this is your first time running CanAM_GEM, you will need to do the one-time setup instructions: [OneTimeSetup\_readme.md] (OneTimeSetup_readme.md)

In the future, you may also try running Yanjun's one-time set up script (needs updating I think):
````
~ryj001/bin/gem4.setenv.once
````

### Reporting issues

If you identify specific bugs or problems in the code, you can report it by creating an [issue canesm](https://gitlab.science.gc.ca/CanESM/CanESM5/issues) or [issue canam](https://gitlab.science.gc.ca/CanESM/CanAM/issues) using the CMIP6(?) issue tracker template. 

If you identify specific bugs or problems in the maestro suite or model config files, you can report it by creating an [issue canam](https://gitlab.science.gc.ca/CanESM/CanAM/issues) using the CMIP6(?) issue tracker template.
 
System issues should continue to be reported to Fouad.


### Setup a new run/experiment

0) If you prefer to do a basic run of a specific branch with little-to-no modifications, then on banting or daley: (*note: gem4.setup will be updated to pull from the CanESM super-repo!*)
````
. ~ryj001/bin/gem4.setup runid=whatever [gemcfg=cmam_lev71] [branch=branchname]	
  # runid will be your experiment name
  # gemcfg is the set of config files and Makefile.user.mk used for this run.
  # branchname needs to be a valid branch in the cccmaphy_v18 repo, default is cmam_xc50.
````

Otherwise, if you'd like to make modifications and/or have more manual control over your run setup, skip (0), and start at (1):

1) On ppp3or4, or banting or daley; Get the CanESM code via `setup-canesm`:

    In the directory where you want to setup the run (e.g. /home/ords/crd/ccrn/$USER/), call `setup-canesm`, specifying at a minimum the runid and the canam_w_gem version of the code to use, e.g. (CHANGE at least runid and ver!):

    AMIP:

        setup-canesm  ver=canam_w_gem config=AMIP runid=XXX

    Coupled:

        setup-canesm  ver=canam_w_gem config=ESM runid=XXX

    where `ver` is a commit/SHA1 checksum from the CanESM5 "super repo" (which will be provided or can be looked for on
    [gitlab](https://gitlab.science.gc.ca/CanESM/CanESM5) or you could use the branch name canam_w_gem to get the head of that branch;
    `config=AMIP` (default) OR `config=ESM` for a coupled run 
    and `runid` is the unique runid. Do not re-use runids of existing runs, even setting up a run on a different user account!
    See Notes below for further details. <br><br>


2) Your code is now located in `./runid/code/CanESM/CanAM` and anything related to gem is in `./runid/code/CanESM/CanAM/gem`, including the maestro suite.

Q: how will we set up the maestro suite properly? Modify Yanjun's set up script? Does the maestro suite even need to be in a ".suites" directory, or can it stay where it is? 

3) Compile the code:

On banting or daley:

````
 cd code_dir/codename
 
 . r.load.dot eccc/mrd/rpn/MIG/GEM/x/4.8-u1.rc5	# set GEM environment
 
 export rpnphy=$(pwd)				# set the RDE build environment for cccmaphy
 
 export SEQ_EXP_HOME=~/.suites/expname		# see expname above. This is in your "run directory".
 
 cccprep   		# which will preprocess the cccdeck files, turning them from .dk and .cdk to .ftn files.
 
 ouv_exp_gem -v
 
 linkit -v
 
 make dep		# if there have been any changes to the code. Skip otherwise
 
 make -j6 libcccma
 
 make gemdm		# take note of the last part of the message on the screen. This shows you where the executable has been saved*
````

4) Configure your set up and run the model:

On ppp3 or ppp4:

-In your run (/.suites/expname)<--(this will likely change) directory, edit experiment.cfg :

````
 runid= your experiment name		# e.g. guz011, cyn002, etc
 
 GEM_ovbin= the path of your executable	# *the .Abs file, which you noted above
 
 GEM_xfer= the path you want your rpn-formatted output
````

-In /configs, edit gem_settings.nml (https://wiki.cmc.ec.gc.ca/wiki/GEM/4.8/gem_settings.nml) and outcfg.out (https://wiki.cmc.ec.gc.ca/wiki/GEM/4.8/outcfg.out) if you want to customize your experiment (e.g., start date, physics options, output options, etc).

-Open maestro window:

````
 xflow &
````

-Once window open, set the date to when you really want to start (e.g., 2003010100), and click the checkmark to the right. Should be yearmmddhh

-Right-click on "main" box and select: "submit" and "submit". 

-If all boxes turned blue, then it worked! rpn files will be in the xfer directory. cccma files (ma_*, pa_*, da_*) will be in the traditional database, as well as in your gem4post directory on sitestore.
 
-If a box turns red, right click on box and "select listings", "latest abort listings" to see the log with error message.


## Continue an existing run (coming back to an experiment)

On banting or daley:

````
 cd ~/code/codename
 	
 . ./.ssmuse_gem
 
 linkit -v		# this will use the storage_model
 
 make buildclean	# if you want a fresh compile after some changes
 
 make dep		# if code changed.
 
 make -j6 libcccma
 
 make gemdm		# Compile and link GEM binaries to create binary executable
````

## making your own branch for development, starting from a branch already on the GIT repo:

On ppp3 or ppp4 or banting/daley:

````
 cd code_dir	# the $USER/runid/code/CanESM directory
 
 git sbranch BRANCH-NAME
 git scheckout BRANCH-NAME
 
  where BRANCH-NAME is the name of your custom branch. If the BRANCH-NAME already exists, then do
    
        git scheckout BRANCH-NAME
    
    You can now go ahead and modify any code you like (in any submodule).

**Add and commit the changes**

    To add changes in all submodules and the super-repo automatically, use (from the top super-repo level, i.e. CanESM):
    
        `git sadd`
    
    you could optionally do custom staging by adding files manually with `git add file`. To commit you can use (from the top level):

        `git scommit` 
        
    This will require you to leave custom commit messages for each repo modified. 

**Push changes back to gitlab** 


    Again, from the super-repo level, push using:
    
        `git spush origin BRANCH-NAME`


## Running CanAM_GEM interactively

For short debugging runs, you may want to run interactively on the ppp machines.

On ppp3 or ppp4:

````
cd codedir

cd GEM_cfgs

ln -sf $SEQ_EXP_HOME/configs cfg_0000

runprep

runmod
````






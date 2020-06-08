# CanAM5 GEM 

** WARNING ** : this document and code is in alpha. There are no guarantees whatsoever!

These are initial instructions to attempt to compile CanAM5-GEM off the canam_gem branch.

1. **Basic profile setup.**  
    See One-time setup below

2. **Clone the CanAM repo.** 
    Typically we put it in home/ords:

    ```
    git clone git@gitlab.science.gc.ca:CanESM/CanAM.git CanAM_gem_tst
    cd CanAM_gem_tst
    git checkout canam_gem
    ```
    This pulls CanAM from the central repo. and checks out the `canam_gem` branch.
    You might use your fork instead in future.

3. **Setup for compilation** 
    Compilation is typically on the backend (banting/daley). 

    ```
     . r.load.dot eccc/mrd/rpn/MIG/GEM/x/4.8-u1.rc5 # set GEM environment (command only available on the back ends)
    

    # Where to scan for code to compile. We are still in CanAM_gem_tst.
    export rpnphy=$(pwd) 

    # Where the build is done. Change as appropriate for you. Gets large!
    export storage_model=/space/hall3/work/eccc/crd/ccrn/users/ncs001/storage_model/
    ```
    
4. **Compile**

    ```
    cd gem
    ouv_exp_gem -v           # setup experiment, deps
    linkit -v                # bring in rpn scripts
    make dep                 # build Makefile.dep.mk
    make -j6 libcccma        # CCCma physics lib build. Note: this builds a gem_* directory in $storage_model. Delete it if you want your updated src code within your repo to be used
    make gemdm               # GEM build
    ```


### One-time setup

The nominal things you need are, in `~./profile` make sure you have ORDENV setup, eg:

   ```
   export ORDENV_SITE_PROFILE=20191220
   export ORDENV_COMM_PROFILE=eccc/20200207
   export ORDENV_GROUP_PROFILE=eccc/cmc/1.9
   . /fs/ssm/main/env/ordenv-boot-20200204.sh
   ```

You need this to be able to get the GEM lib via `r.load`. You might also choose to
add the `storage_model` variable to avoid defining it every time.

### More comprehensive setup

Something like this will be needed in the future, but is likely not needed just for testing.

If this is your first time running CanAM_GEM, you will need to do the one-time setup instructions: [OneTimeSetup\_readme.md] (OneTimeSetup_readme.md).

In the future, you may also try running Yanjun's one-time set up script (needs updating I think):
````
~ryj001/bin/gem4.setenv.once
````






#include "cppdef_config.h"
#/bin/bash

files=`grep "\#ifdef\|\#if def" -ril *`

for f in $files; do
    echo $f
    sed -i '1 i\\#include \"cppdef_config.h"' $f
done


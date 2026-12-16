#!/bin/bash
# version 16.12.26
# @Marine Mathieu-Bugnon

# check if has run change-paths

PROJECT="SETPROJECTPATH"

PDB="3czv"
PROT="Q8N1Q1"
LIG="AZM"
CHECK=1

# check if the project path exists
if [ ! -d "$PROJECT" ]; then
    echo -e "\e[31mProject path $PROJECT does not exist. Please run the change-paths script first.\e[0m"
    exit 1
fi

# check if the Nextflow executable exists
if [ ! -x "SETNEXTFLOWPATH" ]; then
    echo -e "\e[31mNextflow executable not found. Please run the change-paths script first.\e[0m"
    exit 1
fi

##########################
# First test with complex 
##########################

cd $PROJECT/test

echo
echo "-----------------------------------"
echo
echo "Test 1/3"
echo "Testing complexes pipeline on $PDB"
echo

echo $PDB > batch.list

SETNEXTFLOWPATH run $PROJECT/Complexes/complexes_pipeline.nf --list ./batch.list

cp -r $PROJECT/data/complexes/${PDB:1:2}/$PDB ./

test=`comm -13 <(sort -u $PDB/$PDB.log) <(sort -u ref/$PDB.log) | grep -v '^Completed at'`

if grep -q -i failed $PDB/$PDB.log; then
    CHECK=0
    echo -e "\e[31mA process failed. Please check your installation or the logs in test/$PDB\e[0m"
elif [ -z "${test}" ]; then
    echo -e "\e[32mSuccess!\e[0m"
else
    CHECK=0
    echo -e "\e[31mTest not passed, the output is not correct. Please check test/$PDB/$PDB.log and test/ref/$PDB.log\e[0m"
fi

###########################
# Second test with protein 
###########################

echo
echo "-----------------------------------"
echo
echo "Test 2/3"
echo "Testing proteins pipeline on $PROT"
echo

echo $PROT > batch.list

SETNEXTFLOWPATH run $PROJECT/Proteins/proteins_pipeline.nf --list batch.list

cp -r $PROJECT/data/proteins/${PROT:0:1}/$PROT ./

test=`comm -13 <(sort -u $PROT/$PROT.log) <(sort -u ref/$PROT.log) | grep -v '^Completed at'`

if grep -q -i failed $PROT/$PROT.log; then
    echo -e "\e[31mA process failed. Please check your installation or the logs in test/$PROT\e[0m"
    CHECK=0
elif [ -z "${test}" ]; then
    echo -e "\e[32mSuccess!\e[0m"
else
    CHECK=0
    echo -e "\e[31mTest not passed, the output is not correct. Please check test/$PROT/$PROT.log and test/ref/$PROT.log\e[0m"
fi

#########################
# Third test with ligand
#########################

echo
echo "-----------------------------------"
echo
echo "Test 3/3"
echo "Testing ligands pipeline on $LIG"
echo

echo $LIG > batch.list

SETNEXTFLOWPATH run $PROJECT/Ligands/ligands_pipeline.nf --list batch.list

cp -r $PROJECT/data/ligands/${LIG:0:1}/$LIG ./

test=`comm -13 <(sort -u $LIG/$LIG.log) <(sort -u ref/$LIG.log) | grep -v '^Completed at'`

if grep -q -i failed $LIG/$LIG.log; then
    CHECK=0
    echo -e "\e[31mA process failed. Please check your installation or the logs in test/$LIG\e[0m"
elif [ -z "${test}" ]; then
    echo -e "\e[32mSuccess!\e[0m"
else
    CHECK=0
    echo -e "\e[31mTest not passed, the output is not correct. Please check test/$LIG/$LIG.log and test/ref/$LIG.log\e[0m"
fi

echo
echo "-----------------------------------"
echo

if [ $CHECK -eq 1 ]; then
    echo -e "\e[32mAll tests passed successfully! You can now use the pipelines on your data.\e[0m"
    rm -rf .nextflow* work
    rm batch.list
else
    echo -e "\e[31mSome tests failed. Please check the logs and fix the issues before using the pipelines on your data.\e[0m"
fi

echo

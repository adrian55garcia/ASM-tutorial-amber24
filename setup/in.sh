#!/bin/bash
# Writes one MD input per string node (1.in ... N.in, each with a random seed)
# and the groupfile with one sander command line per node.
# Nodes 1..N/2 start from the reactant structure, nodes N/2+1..N from the product.
N=90
top=ZikaNS3h-ssRNA-ATP-protonmassedited.prmtop
reac=initial_structures/reactant_qmmm_eq.rst7
prod=initial_structures/product_qmmm_eq.rst7

rm -f group_file
for i in $(seq 1 $N); do
    sed "s/XXXXX/$RANDOM/" template > $i.in
    if [ $i -le $((N/2)) ]; then crd=$reac; else crd=$prod; fi
    echo "-O -rem 0 -i $i.in -o $i.out -p $top -c $crd -r $i.rst -x $i.nc -inf $i.mdinfo" >> group_file
done

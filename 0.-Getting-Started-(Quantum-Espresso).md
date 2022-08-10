
<aside>

---
ℹ️  These instructions cover how to converge input parameters for a Quantum Espresso calculation.

---
</aside>

# 0. Overview

- For DFT calculations, first you need pseudopotential files. You can obtain pseudos from **[http://www.pseudo-dojo.org](http://www.pseudo-dojo.org)** (or just directly ask Manos)
    - First, choose **type of pseudos**.
        - NC SR: Norm-Conserving Scalar-Relativistic. For non-spin-orbit calculation
        - NC FR: Norm-Conserving Fully-Relativistic. For spin-orbit calculation (Spinor)
    - Second, choose **type of exchange-correlation functional** (PBE/PBEsol/LDA). This has to be consistent with your functional defined in your input script.
    - Third, choose **accuracy**. In most cases, standard is good enough.
    - Last, choose **format**. For Quantum Espresso, use UPF.
- Next, you need to information on the crystal structure.
    - You can search ICSD database [https://icsd.fiz-karlsruhe.de/search/basic.xhtml](https://icsd.fiz-karlsruhe.de/search/basic.xhtml)
    - Type **“Composition”** and **“Number of elements”**. For example, type “Ga N” and “2” for bulk Gallium Nitride.
    - Click one of the found datasets
    - Click **“Export cif”** and download the crystal structure (can be read by VESTA)

# 1. How to write an input script

Following input script shows a typical input script for Quantum Espresso

```fortran
&control
   prefix = 'BN'
   calculation = 'scf'
   restart_mode = 'from_scratch'
   wf_collect = .true.
   tstress = .true.
   tprnfor = .true.
   outdir = './'
   wfcdir = './'
   pseudo_dir = './'
   verbosity = 'high'
/
&system
   ibrav = 4
   celldm(1) = 4.731873875
   celldm(3) = 2.66022364217
   nat = 4
   ntyp = 2
   nbnd = 16
   ecutwfc = 70.0
/
&electrons
   electron_maxstep = 500
   conv_thr = 1.0d-10
   mixing_mode = 'plain'
   mixing_beta = 0.7
   mixing_ndim = 8
   diagonalization = 'david'
   diago_david_ndim = 4
   diago_full_acc = .true.
/
&ions
/
&cell
/
ATOMIC_SPECIES
   B  10.811   b.cpi.UPF
   N  14.007   n.cpi.UPF

ATOMIC_POSITIONS (crystal)
B       0.333333333   0.666666667   0.250000000
B       0.666666667   0.333333333   0.750000000
N       0.333333333   0.666666667   0.750000000
N       0.666666667   0.333333333   0.250000000

K_POINTS automatic
12 12 4 1 1 1
```

- For every DFT calculation, you have two parameters that need to be converged (`ecutwfc` and `K_POINTS`)
- Widely accepted convergence criteria is, the **total energy** of the system has to be converged less than **[the number of atoms in a unit cell] * 0.001 Ry.** Total energy is printed at the last part of the output file.

```fortran
highest occupied, lowest unoccupied level (ev):     4.4204    8.5657

!    total energy              =     -53.18617817 Ry
     Harris-Foulkes estimate   =     -53.18617817 Ry
     estimated scf accuracy    <          9.4E-13 Ry

     The total energy is the sum of the following terms:

     one-electron contribution =     -16.65977311 Ry
     hartree contribution      =      16.40359942 Ry
     xc contribution           =     -16.33682042 Ry
     ewald contribution        =     -36.59318407 Ry

     convergence has been achieved in   9 iterations

     Forces acting on atoms (cartesian axes, Ry/au):

     atom    1 type  1   force =     0.00000000   -0.00000000    0.00000000
```

- Here we have 4 atoms (2 boron and 2 nitrogen), so the convergence criteria should be 0.004 Ry.

# 2. Converge ecutwfc

First, we converge the value of ecutwfc using relatively coarse KPOINTS grid. Here I used the bash script to run multiple calculations with varying ecutwfc.

```fortran
#!/bin/bash

for i in 10 15 20 25 30 35 40 45 50 55 60 65 70 75 80 85 90 95 100
do
    mkdir ecutwfc_$i
    cp batchscript ecutwfc_$i
    cp *UPF ecutwfc_$i
    cd ecutwfc_$i
    cat > scf.in <<EOF
&control
   prefix = 'BN'
   calculation = 'scf'
   restart_mode = 'from_scratch'
   wf_collect = .true.
   tstress = .true.
   tprnfor = .true.
   outdir = './'
   wfcdir = './'
   pseudo_dir = './'
   verbosity = 'high'
/
&system
   ibrav = 4
   celldm(1) = 4.731873875
   celldm(3) = 2.66022364217
   nat = 4
   ntyp = 2
   nbnd = 10
   ecutwfc = $i
/
&electrons
   electron_maxstep = 500
   conv_thr = 1.0d-10
   mixing_mode = 'plain'
   mixing_beta = 0.7
   mixing_ndim = 8
   diagonalization = 'david'
   diago_david_ndim = 4
   diago_full_acc = .true.
/
&ions
/
&cell
/
ATOMIC_SPECIES
   B  10.811   b.cpi.UPF
   N  14.007   n.cpi.UPF

ATOMIC_POSITIONS (crystal)
B       0.333333333   0.666666667   0.250000000
B       0.666666667   0.333333333   0.750000000
N       0.333333333   0.666666667   0.750000000
N       0.666666667   0.333333333   0.250000000

K_POINTS automatic
3 3 1 1 1 1
EOF
   sbatch batchscript
   cd ..
done
```

- Generate a bash file `ecutwfc.sh` and copy and paste the code above.
- Type `chmod 775 ecutwfc.sh`
- Type `./ecutwfc.sh`
- You will get the result like the table below. ecutwfc = 70 is good enough to converge the total energy within 4*0.001 Ry.

| ecutwfc | total energy (Ry) |
| --- | --- |
| 40 | -52.96260538 |
| 45 | -53.07381955 |
| 50 | -53.13618883 |
| 55 | -53.1691291 |
| 60 | -53.18594829 |
| 65 | -53.19441785 |
| 70 | -53.19796946 |
| 75 | -53.19939272 |
| 80 | -53.19996154 |
| 85 | -53.20027258 |
| 90 | -53.20055328 |
| 95 | -53.20084855 |
| 100 | -53.20116372 |

# 3. Converge KPOINTS

Second, we converge KPOINTS using the converged ecutwfc value. Here I used the bash script to run multiple calculations with varying KPOINTS.

```fortran
#!/bin/bash

for i in 1 2 3 4 5 6
do
    mkdir kpoints_$i
    cp batchscript kpoints_$i
    cp *UPF kpoints_$i
    cd kpoints_$i
    cat > scf.in <<EOF
&control
   prefix = 'BN'
   calculation = 'scf'
   restart_mode = 'from_scratch'
   wf_collect = .true.
   tstress = .true.
   tprnfor = .true.
   outdir = './'
   wfcdir = './'
   pseudo_dir = './'
   verbosity = 'high'
/
&system
   ibrav = 4
   celldm(1) = 4.731873875
   celldm(3) = 2.66022364217
   nat = 4
   ntyp = 2
   nbnd = 10
   ecutwfc = 70
/
&electrons
   electron_maxstep = 500
   conv_thr = 1.0d-10
   mixing_mode = 'plain'
   mixing_beta = 0.7
   mixing_ndim = 8
   diagonalization = 'david'
   diago_david_ndim = 4
   diago_full_acc = .true.
/
&ions
/
&cell
/
ATOMIC_SPECIES
   B  10.811   b.cpi.UPF
   N  14.007   n.cpi.UPF

ATOMIC_POSITIONS (crystal)
B       0.333333333   0.666666667   0.250000000
B       0.666666667   0.333333333   0.750000000
N       0.333333333   0.666666667   0.750000000
N       0.666666667   0.333333333   0.250000000

K_POINTS automatic
$((3*i)) $((3*i)) $i 1 1 1
EOF
   sbatch batchscript
   cd ..
done
```

- Generate a bash file `kpoints.sh` and copy and paste the code above.
- Type `chmod 775 kpoints.sh`
- Type `./kpoints.sh`
- You will get the result like the table below. KPOINTS =  6x6x2 is good enough to converge the total energy within 4*0.001 Ry.

| K_POINTS | total energy (Ry) |
| --- | --- |
| 3x3x1 | -53.19796946 |
| 6x6x2 | -53.18625595 |
| 9x9x3 | -53.18618505 |
| 12x12x4 | -53.18617817 |
| 15x15x5 | -53.18617964 |

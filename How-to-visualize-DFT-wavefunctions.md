# How to visualize DFT wavefunctions (1D)

<aside>
💡 These instructions cover how to plot DFT wavefunctions obtained by scf/nscf/bands calculations along z-direction.

</aside>

# 0. Overview

- From scf, nscf, or bands calculations, we can obtain DFT wave function files stored in [`prefix](http://prefix.save).[save](http://prefix.save)` folder. For 3D wave function plot, we use `pp.x` executable. Output files can be directly read by VESTA
- Next, we obtain the wavefunction plot along z-axis by averaging over xy-plane
- For the detailed description for each flag of pp.x, check: [https://www.quantum-espresso.org/Doc/INPUT_PP.html](https://www.quantum-espresso.org/Doc/INPUT_PP.html)

# 1. Generate 3D wavefunction plot

1. Run **scf** calculation
2. Run **nscf** (or **bands**) calculations. Include bands and kpoints you want to analyze 
3. Run `pp.x` executable (implemented in Quantum Espresso) to generate wavefunction files in readable format
    
    ```fortran
    &inputpp
       outdir = './'
       prefix = 'BN'  % prefix has to be consistent with scf/nscf calculations
       plot_num = 7   % 7 generates |ψ_nk|^2. There are other options as well
                      % For example, 1 generates total potential.
       kpoint = 1     % Index of kpoint you included in nscf
       kband = 5      % Band index
    /
    &plot
       iflag = 3
       output_format = 5                 % 5: xcrysden / 6: cube format
       fileout = 'wavefunction_CB_G'    % output file name
    /
    ```
    
4. The format of output file (xcrysden format) is:
    
    ```fortran
    CRYSTAL
     PRIMVEC
        2.503999820    0.000000000    0.000000000
       -1.251999910    2.168527455    0.000000000
        0.000000000    0.000000000   20.031998556
     PRIMCOORD
               2           1
    B        -0.000000000    1.445684970   10.015999278
    N         1.251999910    0.722842485   10.015999278
    BEGIN_BLOCK_DATAGRID_3D
    3D_PWSCF
    BEGIN_DATAGRID_3D_UNKNOWN
        26    26   217  
      0.000000  0.000000  0.000000
        2.504000    0.000000    0.000000
       -1.252000    2.168527    0.000000
        0.000000    0.000000   20.031999
    0.476592E-04  0.475534E-04  0.473894E-04  0.473897E-04  0.475217E-04  0.475858E-04
    0.475313E-04  0.474895E-04  0.475331E-04  0.475896E-04  0.475945E-04  0.475767E-04
    …
    ```
    
    - You have total 26 x 26 x 217 data grid. FFT-dimension is (25, 25, 216).
    - If you use norm-conserving pseudopotentials, sum of the all data * dV (volume in atomic units) should be 1.

# 2. Generate 1D wavefunction plot

1. To generate 1D wavefunction plot, we have to use our group code: `xsf_integrate_potential_for_1D_plotting.F90`
    
    ```fortran
    PROGRAM main
      !-- program to average 3D data from pp.x in XCRYSDEN format 
      !-- in x-y plane so it can be easily visualized in 1D along z-axis.
      !-- Note: y-units of plot_num = (1,2,11), i.e. various Potentials, are Rydberg.
      !-- 
      !-- modified for cleaner code and clearer output by DJB 2016-12-15
      !-- modified for integrating potential and preserving correct units by DJB 2014-05-15
      !-- modified to accept standard XSF input format 2012-07-17
      !-- based on isosurface integration code written by ESK and DJB
      IMPLICIT none
    
      INTEGER, PARAMETER :: dp = selected_real_kind(10,15)
      CHARACTER(LEN=100) :: filename1 , x , filename2
      INTEGER :: np(3), i,j,ix,iy,iz, nxmax,nymax,nzmax,Natom
      REAL(dp), ALLOCATABLE :: rho(:,:,:) 
      REAL(dp) :: origin(3),a(3),b(3),c(3),da(3),db(3),dc(3),dV,qtotal,V,zpos,dcAng
      REAL(dp), PARAMETER :: bohr2ang = 0.529177249 
    
      PRINT*,'Enter charge density XSF filename'
      READ*,filename1
    
      OPEN(UNIT=1,FILE=filename1)
      PRINT*,'Reading from file "',filename1,'"'
      READ(1,*),x
      READ(1,*),x
    
      !-- read basis vectors from header
      READ(1,*) a(:)
      READ(1,*) b(:)
      READ(1,*) c(:)
      PRINT*,'Basis vectors (Angstrom)'
      PRINT*, a(:)
      PRINT*, b(:)
      PRINT*, c(:)
      
      READ(1,*),x
      READ(1,*),Natom
      PRINT*,'Number of atoms = ', Natom
    
      !-- advance to 3D-data section of file
      DO i = 1,(Natom+3)
         READ(1,*),x
      END DO
    
      !-- Read dimensions of 3D-data grid
      READ(1,*) np(1),np(2),np(3)
      PRINT*, np(1),np(2),np(3)
      ALLOCATE(rho(np(1),np(2),np(3)))
      nxmax = np(1)-1
      nymax = np(2)-1
      nzmax = np(3)-1
    
      !-- Read origin position and skip repeat of basis vectors
      PRINT*,'Origin'
      READ(1,*) origin(:)
      PRINT*, origin(:)
      READ(1,*),x
      READ(1,*),x
      READ(1,*),x
    
      !-- Convert read vectors from Angstrom to Bohr
      origin = origin/bohr2ang
      a = a/bohr2ang
      b = b/bohr2ang
      c = c/bohr2ang
    
      !-- read 3D-data into matrix 'rho'
      READ(1,*) (((rho(ix,iy,iz),ix=1,np(1)),iy=1,np(2)),iz=1,np(3))
      CLOSE(1)
    
      !-- compute volume of finite element
      da = a/nxmax
      db = b/nymax
      dc = c/nzmax
      dV = dc(1)*(da(2)*db(3)-da(3)*db(2)) - dc(2)*(da(1)*db(3)-da(3)*db(1)) + dc(3)*(da(1)*db(2)-da(2)*db(1))
    
      !-- volume of cell for error checking purposes
      V = c(1)*(a(2)*b(3)-a(3)*b(2)) - c(2)*(a(1)*b(3)-a(3)*b(1)) + c(3)*(a(1)*b(2)-a(2)*b(1))
    
      dcAng = dc(3)*bohr2Ang
    
      !-- compute the average potential in the xy-slice and write vs z-position
      filename2 = 'xy_averaged.dat'
      OPEN(unit=2,FILE=filename2)
      WRITE(2,*) '#z-position (Angstrom), averaged_value_in_xy-slice_at_z (?)'
      DO iz = 1,nzmax
         zpos = (iz-1.0)/nzmax
         WRITE(2,*) (iz-1)*dcAng, SUM( rho( 1:nxmax, 1:nymax, iz))/(nxmax*nymax)
      END DO
      CLOSE(2)
      PRINT*, 'DONE'
    
    END PROGRAM main
    ```
    
2. To compete this code on NERSC, type:
    
    `ftn -DMPI -o (name of executable) xsf_integrate_potential_for_1D_plotting.f90`
    
3. Type `./(name of executable)` to run the code

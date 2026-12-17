# Filename: HCm-Teff_v5.6.py

#####################
###### IMPORTS ######
#####################

import string
import numpy as np
import sys
import os
from datetime import datetime


#######################
###### FUNCTIONS ######
#######################

#Function for interpolation of grids
def interpolate(grid,z,zmin,zmax,n,param):
   if param == 1:
      label_t = 'Teff'
   else:
      label_t = 'f_abs'
   fixed = [name for name in ('12logOH', label_t, 'logUsp') if name != z]
   grid = grid[np.lexsort((grid[z], grid[fixed[1]], grid[fixed[0]]))]
   rows = []
   for row in range(len(grid)):
      if zmin <= grid[z][row] <= zmax:
         rows.append(tuple(grid[row]))
      if row == len(grid)-1:
         continue
      if any(grid[name][row] != grid[name][row+1] for name in fixed):
         continue
      for step in range(1,n):
         fraction = float(step)/n
         value = grid[z][row]+fraction*(grid[z][row+1]-grid[z][row])
         if zmin <= value <= zmax:
            rows.append(tuple(grid[col][row]+fraction*(grid[col][row+1]-grid[col][row]) for col in grid.dtype.names))
   return np.array(rows,dtype=grid.dtype)


def perturb(flux,error):
   if not np.isfinite(flux) or flux <= 0:
      return 0.
   if not np.isfinite(error) or error < 0:
      error = 0.
   value = 0.
   while value <= 0:
      value = np.random.normal(flux,max(error,0.01*flux))
   return value


def metallicity_grid(grid,OH,label_t):
   metals = np.unique(grid['12logOH'])
   OH = np.clip(OH,metals[0],metals[-1])
   upper = np.searchsorted(metals,OH)
   if metals[upper] == OH:
      return grid[grid['12logOH'] == OH]
   lower = upper-1
   g0 = grid[grid['12logOH'] == metals[lower]]
   g1 = grid[grid['12logOH'] == metals[upper]]
   if len(g0) != len(g1):
      raise ValueError('Incompatible model sequences for metallicity interpolation')
   fraction = (OH-metals[lower])/(metals[upper]-metals[lower])
   result = np.empty(len(g0),dtype=grid.dtype)
   for col in grid.dtype.names:
      result[col] = g0[col]+fraction*(g1[col]-g0[col])
   return result


def diagnostic_chi(grid,ratio):
   numerator,denominator,observed = ratio
   chi = np.full(len(grid),100.)
   valid = (grid[numerator] > 0) & (grid[denominator] > 0)
   chi[valid] = (np.log10(grid[numerator][valid]/grid[denominator][valid])-observed)**2/max(abs(observed),1e-5)
   return chi


def fit_grid(grid,diagnostics,helium,label_t,heii):
   if heii > 0:
      grid = grid[grid['HeII_4686'] > 0]
   if len(grid) == 0:
      return None
   chi2 = np.zeros(len(grid))
   for ratio in diagnostics:
      chi2 += diagnostic_chi(grid,ratio)**2
   if helium:
      chi2 += np.mean([diagnostic_chi(grid,ratio)**2 for ratio in helium],axis=0)
   weights = 1./np.maximum(chi2,1e-24)
   T = np.average(grid[label_t],weights=weights)
   U = np.average(grid['logUsp'],weights=weights)
   eT = np.sqrt(np.average((grid[label_t]-T)**2,weights=weights))
   eU = np.sqrt(np.average((grid['logUsp']-U)**2,weights=weights))
   return T,U,eT,eU


#################
##### LOGO ######
#################

def print_logo():
    logo_lines = [
        " ",
        " ",
        "    =================================",
        "    |                               |",
        "    |   H    H   CCCCC  m       m   |",
        "    |   H    H  C       m m   m m   |",
        "    |   HHHHHH  C       m   m   m   |",
        "    |   H    H  C       m       m   |",
        "    |   H    H   CCCCC  m       m   |",
        "    |                               |",
        "    =================================",
         
    ]

    full_name = "                       HII-CHI-Mistry"

    # Print the logo in huge letters
    for line in logo_lines:
        print(line)

    # Print the full name in smaller font
    print(full_name)
    print(" ")

if __name__ == "__main__":
    print_logo()

################################
###### INITIAL ITERATIONS ######
################################

#Description of the code
print (' ---------------------------------------------------------------------')
print ('This is HII-CHI-mistry-Teff v. 5.6')
print (' See Perez-Montero et al (2019) for details')
print ( ' Insert the name of your input text file with all or some of the following columns:')
print (' 12+log(O/H)')
print (' 1549 CIV]')
print (' 1909 CIII]')
print (' 3727 [OII]')
print (' 4471 HeI')
print (' 4686 HeII')
print (' 4740 [ArIV]')
print (' 4959,5007 [OIII]')
print (' 5876 HeI')
print (' 6584 [NII]')
print (' 6678 HeI')
print (' 6717+31 [SII]')
print (' 7135 [ArIII]')
print (' 9069, 9532 [SIII]') 
print ('')
print ('with their corresponding labels and errors in adjacent columns')
print ('---------------------------------------------------------------------')
print ('')



# Input file reading
if len(sys.argv) == 1:
   if int(sys.version[0]) < 3:
      input00 = raw_input('Insert input file name:')
   else:
      input00 = input('Insert input file name:')
else:
   input00 = str(sys.argv[1])
with open(input00) as file:
   n_comments = sum(line.startswith('#') for line in file)
input0 = np.genfromtxt(input00,dtype=None,names=True,encoding='ascii',skip_header=n_comments)
print ('The input file is:'+input00)
print ('')

if input0.size == 1:
   input1 = np.stack((input0,input0))
else:
   input1 = input0


# Iterations for Montecarlo error derivation
if len(sys.argv) < 3:
   n = 25
else:
   n = int(sys.argv[2])
if n < 1:
   raise ValueError('Number of Monte Carlo iterations must be positive')
print ('The number of iterations for MonteCarlo simulation is: ',n)
print ('')


#################################################
###### NON INTERACTIVE OR INTERACTIVE CODE ######
#################################################

interactive = True #Change this value to False to run the code in non-interactive mode

#Questions (inputs fromt terminal)
question1 = interactive #Election of the quantities to be estimated
question2 = interactive #Question for the grids of models (only if "param" is set to 1)
question3 = interactive #Question for the geometry of photoionization models (only if "param" is set to 1)
question4 = interactive #Question for the grid of models (only if "param" is set to 2)
question5 = interactive #Question to use or not interpolation for the grids

#Set values to operate
if question1 == False:
   param = 2 #Choose quantity: (1) Effective temperature and ionization parameter; (2) photon absorption fraction and ionization parameter
if question2 == False and param == 1:
   sed = 2 #Choose grid of models: (1) WM-Basic  (30-60 kK); (2) WM-Basic  (30-60 kK) and Rauch (80-120 kK) stellar atmospheres; (3) Black body (30-100 kK)
if question3 == False and param == 1:
   geo = 1 #Choose value for the geometry: (1) Plane-parallel geometry; (2) Spherical geometry
if question4 == False and param == 2:
   sed_fabs = 1 #Choose grid of models: (1) BPASS cluster atmospheres, age = 4 Myr, Mup = 300, x = 1.35, w/binaries, Z* = Zg; (2) BPASS cluster atmospheres, age = 4 Myr, Mup = 300, x = 1.35, w/binaries, Z* = 1e-5'; (3) Black Body, T = 1e5 K
if question5 == False:
   inter = 0 #Choose value to perform interpolation: (0) no interpolation; (1) interpolation.  Replace value for the given option

   
#############################################
###### SELECTION OF THE GRID OF MODELS ######
#############################################

# Interface with the user
print ('')
while question1:
   print ('-------------------------------------------------')
   print ('------------')
   print ('(1) Effective temperature and ionization parameter')
   print ('(2) Photon absorption fraction and ionization parameter')
   print ('')
   #print('Other SED')
   #print('---------')
   #print ('(3) Different library')
   print('-------------------------------------------------')
   if int(sys.version[0]) < 3:
      param = raw_input('Choose derived parameters: ')
   else:
      param = input('Choose derived parameters: ')
   if param == '1' or param == '2': question1 = False

print ('')
if str(param) == '1': 
   sed_fabs = 0
   while question2:
      print ('---------------------------------------------------------------------')
      print ('(1) WM-Basic  (30-60 kK) ')
      print ('(2) WM-Basic  (30-60 kK) and Rauch (80-120 kK) stellar atmospheres')
      print ('(3) Black body (30-100 kK)')
      print ('---------------------------------------------------------------------')

      if int(sys.version[0]) < 3:
         sed = raw_input('Choose models:')
      else:
         sed = input('Choose and models:')
      if sed == '1' or sed == '2' or sed == '3': question2 = False
      print ('')
   while question3:
      print ('(1) Plane-parallel geometry')
      print ('(2) Spherical geometry')
      print ('---------------------------------------------------------------------')
      if int(sys.version[0]) < 3:
         geo = raw_input('Choose geometry of the models: ')
      else:
         geo = input('Choose geometry of the models: ')
      if geo == '1' or geo == '2': question3 = False
   print('')


if str(param) == '2':
   print ('')
   sed = 0
   geo = 0
   while question4:
      print ('---------------------------------------------------------------------')
      print ('(1) BPASS cluster atmospheres, age = 4 Myr, Mup = 300, x = 1.35, w/binaries, Z* = Zg')
      print ('(2) BPASS cluster atmospheres, age = 4 Myr, Mup = 300, x = 1.35, w/binaries, Z* = 1e-5')
      print ('(3) Black Body, T = 1e5 K')
      print ('---------------------------------------------------------------------')

      if int(sys.version[0]) < 3:
         sed_fabs = raw_input('Choose models:')
      else:
         sed_fabs = input('Choose models:')
      if sed_fabs == '1' or sed_fabs == '2' or sed_fabs == '3': question4 = False


while question5:
   if int(sys.version[0]) < 3:
      inter = raw_input('Choose models [0] No interpolated [1] Interpolated: ')
   else:
      inter = input('Choose models [0] No interpolated [1] Interpolated: ')
   if inter == '0' or inter == '1': question5 = False
print ('')


param = int(param)
sed = int(sed)
sed_fabs = int(sed_fabs)
geo = int(geo)
inter = int(inter)


if geo==1 and sed == 1:
   bin = 99
   file_lib = 'C17_WMb_Teff_30-60_pp.dat'
   #Counting comments:
   n_comments = 0
   with open('Libraries_teff/'+file_lib, 'r') as file:
      for line in file:
         if line[0] == '#':
            n_comments += 1
   grid_aux = np.genfromtxt('Libraries_teff/'+file_lib,dtype=None,names=True, encoding = 'ascii', skip_header=n_comments)
   if inter == 0:
      sed_type = 'WM-Basic stellar atmosphere. Plane-parallel geometry. Not interpolated'
      print ('Teff and U calculation using WM-Basic models with plane-paralell geometry and non-interpolation')
   elif inter == 1:
      sed_type = 'WM-Basic stellar atmosphere. Plane-parallel geometry. Interpolated'
      print ('Teff and U calculation using WM-Basic models with plane-paralell geometry and interpolation')
elif geo==2 and sed == 1:
   bin = 99
   file_lib = 'C17_WMb_Teff_30-60_sph.dat'
   #Counting comments:
   n_comments = 0
   with open('Libraries_teff/'+file_lib, 'r') as file:
      for line in file:
         if line[0] == '#':
            n_comments += 1
   grid_aux = np.genfromtxt('Libraries_teff/'+file_lib,dtype=None,names=True, encoding = 'ascii', skip_header=n_comments)
   if inter == 0:
      sed_type = 'WM-Basic stellar atmosphereSpherical geometry. Not interpolated'
      print ('Teff and U calculation using WM-Basic models with spherical geometry and non-interpolation')
   elif inter == 1:
      sed_type = 'WM-Basic stellar atmosphere. Spherical geometry. Interpolated'
      print ('Teff and U calculation using WM-Basic models with spherical geometry and interpolation')

elif geo==1 and sed == 2:
   bin = 132
   file_lib = 'C17_WMb+Rauch_Teff_30-120_pp.dat'
   #Counting comments:
   n_comments = 0
   with open('Libraries_teff/'+file_lib, 'r') as file:
      for line in file:
         if line[0] == '#':
            n_comments += 1
   grid_aux = np.genfromtxt('Libraries_teff/'+file_lib,dtype=None,names=True, encoding = 'ascii', skip_header=n_comments)
   if inter == 0:
      sed_type = 'WM-Basic and Rauch stellar atmosphere. Plane-parallel geometry. Not interpolated'
      print ('Teff and U calculation using WM-Basic and Rauch models with plane-parallel geometry and non-interpolation')
   elif inter == 1:
      sed_type = 'WM-Basic and Rauch stellar atmosphere. Plane-parallel geometry. Interpolated'
      print ('Teff and U calculation using WM-Basic and Rauch models with plane-parallel geometry and interpolation')
elif geo==2 and sed == 2:
   bin = 132
   file_lib = 'C17_WMb+Rauch_Teff_30-120_sph.dat'
   #Counting comments:
   n_comments = 0
   with open('Libraries_teff/'+file_lib, 'r') as file:
      for line in file:
         if line[0] == '#':
            n_comments += 1
   grid_aux = np.genfromtxt('Libraries_teff/'+file_lib,dtype=None,names=True, encoding = 'ascii', skip_header=n_comments)
   if inter == 0:
      sed_type = 'WM-Basic  and Rauch stellar atmosphereSpherical geometry. Not interpolated'
      print ('Teff and U calculation using WM-Basic and Rauch models with spherical geometry and non-interpolation')
   elif inter == 1:
      sed_type = 'WM-Basic and Rauch stellar atmosphere. Spherical geometry. Interpolated'
      print ('Teff and U calculation using WM-Basic and Rauch models with spherical geometry and interpolation')

elif geo==1 and sed == 3:
   bin = 143
   file_lib = 'C17_bb_Teff_30-100_pp.dat'
   #Counting comments:
   n_comments = 0
   with open('Libraries_teff/'+file_lib, 'r') as file:
      for line in file:
         if line[0] == '#':
            n_comments += 1
   grid_aux = np.genfromtxt('Libraries_teff/'+file_lib,dtype=None,names=True, encoding = 'ascii', skip_header=n_comments)
   if inter == 0:
      sed_type = 'Black body. Plane-parallel geometry. Not interpolated'
      print ('Teff and U calculation using black body models with plane-parallel geometry and non-interpolation')
   elif inter == 1:
      sed_type = 'Black body. Plane-parallel geometry. Interpolated'
      print ('Teff and U calculation using black body models with plane-parallel geometry and interpolation')
elif geo==2 and sed == 3:
   bin = 143
   file_lib = 'C17_bb_Teff_30-100_sph.dat'
   #Counting comments:
   n_comments = 0
   with open('Libraries_teff/'+file_lib, 'r') as file:
      for line in file:
         if line[0] == '#':
            n_comments += 1
   grid_aux = np.genfromtxt('Libraries_teff/'+file_lib,dtype=None,names=True, encoding = 'ascii', skip_header=n_comments)
   if inter == 0:
      sed_type = 'Black body. spherical geometry. Not interpolated'
      print ('Teff and U calculation using black body models with spherical geometry and non-interpolation')
   elif inter == 1:
      sed_type = 'Black body. spherical geometry. Interpolated'
      print ('Teff and U calculation using black body models with spehrical geometry and interpolation')

elif sed_fabs == 1:
   sed_type = 'BPASS cluster atmospheres, Mup = 300 with binaries, Z = Zg. Spherical geometry'
   bin = 88
   file_lib = 'C17_bpass21_imf135_300_sph_esc_Zg.dat'
   #Counting comments:
   n_comments = 0
   with open('Libraries_teff/'+file_lib, 'r') as file:
      for line in file:
         if line[0] == '#':
            n_comments += 1
   grid_aux = np.genfromtxt('Libraries_teff/'+file_lib,dtype=None,names=True, encoding = 'ascii', skip_header=n_comments)
   if inter == 0:
      sed_type ='BPASS cluster atmospheres, Mup = 300, x = 1.35, age = 4 Myr. and Z* = Zg. Not interpolated'
      print ('F_abs and U calculation using BPASS models withz* = Zg and non-interpolation')
   elif inter == 1:
      sed_type ='BPASS cluster atmospheres, Mup = 300, x = 1.35, age = 4 Myr. and Z* = Zg. Interpolated'
      print ('F_abs and U calculation using BPASS models with Z* = Zg and interpolation')

elif sed_fabs == 2:
   bin = 88
   file_lib = 'C17_bpass21_imf135_300_sph_esc_Z5.dat'
   #Counting comments:
   n_comments = 0
   with open('Libraries_teff/'+file_lib, 'r') as file:
      for line in file:
         if line[0] == '#':
            n_comments += 1
   grid_aux = np.genfromtxt('Libraries_teff/'+file_lib,dtype=None,names=True, encoding = 'ascii', skip_header=n_comments)
   if inter == 0:
      sed_type ='BPASS cluster atmospheres, Mup = 300, x = 1.35, age = 4 Myr. Z* = 1e-5. Not interpolated'
      print ('F_abs and U calculation using BPASS models with Z* = 1e-5 and non-interpolation')
   elif inter == 1:
      sed_type ='BPASS cluster atmospheres, Mup = 300, x = 1.35, age = 4 Myr. Z* = 1e-5. Interpolated'
      print ('F_abs and U calculation using BPASS models with Z* = 1e-5 and interpolation')

elif sed_fabs == 3:
   bin = 88
   file_lib = 'C17_bb_T10.0_sph_esc.dat'
   #Counting comments:
   n_comments = 0
   with open('Libraries_teff/'+file_lib, 'r') as file:
      for line in file:
         if line[0] == '#':
            n_comments += 1
   grid_aux = np.genfromtxt('Libraries_teff/'+file_lib,dtype=None,names=True, encoding = 'ascii', skip_header=n_comments)
   if inter == 0:
      sed_type ='Black-body, T* = 1e5 K. Not interpolated'
      print ('F_abs and U calculation using Black-body 1e5 K models  and non-interpolation')
   elif inter == 1:
      sed_type ='Black-body, T* = 1e5 K.  Interpolated'
      print ('F_abs and U calculation using Black-body T* 1e5 K and interpolation')


#Different library
elif sed==4:
   file_lib = new_library
   #Counting comments:
   n_comments = 0
   with open('Libraries_teff/'+new_library, 'r') as file:
      for line in file:
         if line[0] == '#':
            n_comments += 1  
   grid_aux = np.genfromtxt('Libraries_teff/'+new_library,dtype=None,names=True, encoding = 'ascii', skip_header=n_comments)
   if inter == 0:
      sed_type = 'User file ' + new_library + ' used as library for the models no interpolated'
      print ('No interpolation for the library '+new_library)
      res_NO = 0.125
   elif inter == 1:
      sed_type = 'User file ' + new_library + ' used as library for the models interpolated'
      print ('Interpolation for the library '+new_library)

###########################################
###### SUMMARY OF THE GRID OF MODELS ######
###########################################

#Final grid: no limitations
grid = grid_aux
print ('-------------------------------------------------')
print ('Summary of the models')
print ('---------------------')
print('The following grid is going to be used:')
print('- Full library: '+file_lib)
print('       Total number of models: ' + str(len(grid)))
print ('-------------------------------------------------')
print ('')


#################################################
###### CREATING ARRAY TO STORE ESTIMATIONS ######
#################################################

OHffs = []
eOHffs = []
Teffs = []
eTeffs = []
logUffs = []
elogUffs = []

#Labels to check information provided in the input file
Label_ID = False
Label_OH = False
Label_eOH = False
Label_CIV = False
Label_eCIV = False
Label_CIII = False
Label_eCIII = False
Label_OII = False
Label_eOII = False
Label_OIII_4959 = False
Label_eOIII_4959 = False
Label_OIII_5007 = False
Label_eOIII_5007 = False
Label_SII = False
Label_eSII = False
Label_SII_6716 = False
Label_eSII_6716 = False
Label_SII_6731 = False
Label_eSII_6731 = False
Label_SIII_9069 = False
Label_eSIII_9069 = False
Label_SIII_9532 = False
Label_eSIII_9532 = False
Label_HeI_4471 = False
Label_eHeI_4471 = False
Label_HeI_5876 = False
Label_eHeI_5876 = False
Label_HeI_6678 = False
Label_eHeI_6678 = False
Label_HeII_4686 = False
Label_eHeII_4686 = False
Label_ArIV_4740 = False
Label_eArIV_4740 = False
Label_ArIII_7135 = False
Label_eArIII_7135 = False
Label_NII_6584 = False
Label_eNII_6584 = False


for col in range(0,len(input1.dtype.names),1):
   if input1.dtype.names[col] == 'ID':
      Label_ID = True
   if input1.dtype.names[col] == '12logOH':
      Label_OH = True
   if input1.dtype.names[col] == 'e12logOH':
      Label_eOH = True
   if input1.dtype.names[col] == 'CIV_1549':
      Label_CIV = True
   if input1.dtype.names[col] == 'eCIV_1549':
      Label_eCIV = True
   if input1.dtype.names[col] == 'CIII_1909':
      Label_CIII = True
   if input1.dtype.names[col] == 'eCIII_1909':
      Label_eCIII = True
   if input1.dtype.names[col] == 'OII_3727':
      Label_OII = True
   if input1.dtype.names[col] == 'eOII_3727':
      Label_eOII = True
   if input1.dtype.names[col] == 'OIII_4959':
      Label_OIII_4959 = True
   if input1.dtype.names[col] == 'eOIII_4959':
      Label_eOIII_4959 = True
   if input1.dtype.names[col] == 'OIII_5007':
      Label_OIII_5007 = True
   if input1.dtype.names[col] == 'eOIII_5007':
      Label_eOIII_5007 = True
   if input1.dtype.names[col] == 'SII_6725':
      Label_SII = True
   if input1.dtype.names[col] == 'eSII_6725':
      Label_eSII = True
   if input1.dtype.names[col] == 'SII_6716':
      Label_SII_6716 = True
   if input1.dtype.names[col] == 'SII_6731':
      Label_SII_6731 = True
   if input1.dtype.names[col] == 'eSII_6716':
      Label_eSII_6716 = True
   if input1.dtype.names[col] == 'eSII_6731':
      Label_eSII_6731 = True
   if input1.dtype.names[col] == 'SIII_9069':
      Label_SIII_9069 = True
   if input1.dtype.names[col] == 'eSIII_9069':
      Label_eSIII_9069 = True
   if input1.dtype.names[col] == 'SIII_9532':
      Label_SIII_9532 = True
   if input1.dtype.names[col] == 'eSIII_9532':
      Label_eSIII_9532 = True
   if input1.dtype.names[col] == 'HeI_4471':
      Label_HeI_4471 = True
   if input1.dtype.names[col] == 'eHeI_4471':
      Label_eHeI_4471 = True
   if input1.dtype.names[col] == 'HeI_5876':
      Label_HeI_5876 = True
   if input1.dtype.names[col] == 'eHeI_5876':
      Label_eHeI_5876 = True
   if input1.dtype.names[col] == 'HeI_6678':
      Label_HeI_6678 = True
   if input1.dtype.names[col] == 'eHeI_6678':
      Label_eHeI_6678 = True
   if input1.dtype.names[col] == 'HeII_4686':
      Label_HeII_4686 = True
   if input1.dtype.names[col] == 'eHeII_4686':
      Label_eHeII_4686 = True
   if input1.dtype.names[col] == 'ArIV_4740':
      Label_ArIV_4740 = True
   if input1.dtype.names[col] == 'eArIV_4740':
      Label_eArIV_4740 = True
   if input1.dtype.names[col] == 'ArIII_7135':
      Label_ArIII_7135 = True
   if input1.dtype.names[col] == 'eArIII_7135':
      Label_eArIII_7135 = True
   if input1.dtype.names[col] == 'NII_6584':
      Label_NII_6584 = True
   if input1.dtype.names[col] == 'eNII_6584':
      Label_eNII_6584 = True


if Label_ID == False:
   Names = np.arange(1,input1.size+1,1)
else:
   Names = input1['ID']
if Label_OH == False:
   logOH = np.zeros(input1.size)
else:
   logOH = input1['12logOH']
if Label_eOH == False:
   elogOH = np.zeros(input1.size)
else:
   elogOH = input1['e12logOH']
if Label_CIV == False:
   CIV_1549 = np.zeros(input1.size)
else:
   CIV_1549 = input1['CIV_1549']
if Label_eCIV == False:
   eCIV_1549 = np.zeros(input1.size)
else:
   eCIV_1549 = input1['eCIV_1549']
if Label_CIII == False:
   CIII_1909 = np.zeros(input1.size)
else:
   CIII_1909 = input1['CIII_1909']
if Label_eCIII == False:
   eCIII_1909 = np.zeros(input1.size)
else:
   eCIII_1909 = input1['eCIII_1909']
if Label_OII == False:
   OII_3727 = np.zeros(input1.size)
else:
   OII_3727 = input1['OII_3727']
if Label_eOII == False:
   eOII_3727 = np.zeros(input1.size)
else:
   eOII_3727 = input1['eOII_3727']
if Label_OIII_5007 == False:
   OIII_5007 = np.zeros(input1.size)
else:
   OIII_5007 = input1['OIII_5007']
if Label_eOIII_5007 == False:
   eOIII_5007 = np.zeros(input1.size)
else:
   eOIII_5007 = input1['eOIII_5007']
if Label_OIII_4959 == False:
   OIII_4959 = np.zeros(input1.size)
else:
   OIII_4959 = input1['OIII_4959']
if Label_eOIII_4959 == False:
   eOIII_4959 = np.zeros(input1.size)
else:
   eOIII_4959 = input1['eOIII_4959']
if Label_SII_6716 == False:
   SII_6716 = np.zeros(input1.size)
else:
   SII_6716 = input1['SII_6716']
if Label_eSII_6716 == False:
   eSII_6716 = np.zeros(input1.size)
else:
   eSII_6716 = input1['eSII_6716']
if Label_SII_6731 == False:
   SII_6731 = np.zeros(input1.size)
else:
   SII_6731 = input1['SII_6731']
if Label_eSII_6731 == False:
   eSII_6731 = np.zeros(input1.size)
else:
   eSII_6731 = input1['eSII_6731']
if Label_SII == False:
   SII_6725 = np.zeros(input1.size)
else:
   SII_6725 = input1['SII_6725']
if Label_eSII == False:
   eSII_6725 = np.zeros(input1.size)
else:
   eSII_6725 = input1['eSII_6725']
if Label_SIII_9069 == False:
   SIII_9069 = np.zeros(input1.size)
else:
   SIII_9069 = input1['SIII_9069']
if Label_eSIII_9069 == False:
   eSIII_9069 = np.zeros(input1.size)
else:
   eSIII_9069 = input1['eSIII_9069']
if Label_SIII_9532 == False:
   SIII_9532 = np.zeros(input1.size)
else:
   SIII_9532 = input1['SIII_9532']
if Label_eSIII_9532 == False:
   eSIII_9532 = np.zeros(input1.size)
else:
   eSIII_9532 = input1['eSIII_9532']
if Label_HeI_4471 == False:
   HeI_4471 = np.zeros(input1.size)
else:
   HeI_4471 = input1['HeI_4471']
if Label_eHeI_4471 == False:
   eHeI_4471 = np.zeros(input1.size)
else:
   eHeI_4471 = input1['eHeI_4471']
if Label_HeI_5876 == False:
   HeI_5876 = np.zeros(input1.size)
else:
   HeI_5876 = input1['HeI_5876']
if Label_eHeI_5876 == False:
   eHeI_5876 = np.zeros(input1.size)
else:
   eHeI_5876 = input1['eHeI_5876']
if Label_HeI_6678 == False:
   HeI_6678 = np.zeros(input1.size)
else:
   HeI_6678 = input1['HeI_6678']
if Label_eHeI_6678 == False:
   eHeI_6678 = np.zeros(input1.size)
else:
   eHeI_6678 = input1['eHeI_6678']
if Label_HeII_4686 == False:
   HeII_4686 = np.zeros(input1.size)
else:
   HeII_4686 = input1['HeII_4686']
if Label_eHeII_4686 == False:
   eHeII_4686 = np.zeros(input1.size)
else:
   eHeII_4686 = input1['eHeII_4686']
if Label_ArIV_4740 == False:
   ArIV_4740 = np.zeros(input1.size)
else:
   ArIV_4740 = input1['ArIV_4740']
if Label_eArIV_4740 == False:
   eArIV_4740 = np.zeros(input1.size)
else:
   eArIV_4740 = input1['eArIV_4740']
if Label_ArIII_7135 == False:
   ArIII_7135 = np.zeros(input1.size)
else:
   ArIII_7135 = input1['ArIII_7135']
if Label_eArIII_7135 == False:
   eArIII_7135 = np.zeros(input1.size)
else:
   eArIII_7135 = input1['eArIII_7135']
if Label_NII_6584 == False:
   NII_6584 = np.zeros(input1.size)
else:
   NII_6584 = input1['NII_6584']
if Label_eNII_6584 == False:
   eNII_6584 = np.zeros(input1.size)
else:
   eNII_6584 = input1['eNII_6584']

################################################################
###### OUTPUT FORMAT AND INFORMATION: ONLY EMISSION LINES ######
################################################################

#Creation of output only with information from inputs
aux_list = []
aux_list.append(('ID','U'+str(max(12,max(len(str(name)) for name in Names)))))
if Label_CIV == True:
   aux_list.append(('CIV_1549', float))
if Label_eCIV == True:
   aux_list.append(('eCIV_1549', float))
if Label_CIII == True:
   aux_list.append(('CIII_1909', float))
if Label_eCIII == True:
   aux_list.append(('eCIII_1909', float))
if Label_OII == True:
   aux_list.append(('OII_3727', float))
if Label_eOII == True:
   aux_list.append(('eOII_3727', float))
if Label_OIII_4959 == True:
   aux_list.append(('OIII_4959', float))
if Label_eOIII_4959 == True:
   aux_list.append(('eOIII_4959', float))
if Label_OIII_5007 == True:
   aux_list.append(('OIII_5007', float))
if Label_eOIII_5007 == True:
   aux_list.append(('eOIII_5007', float))
if Label_SII == True:
   aux_list.append(('SII_6725', float))
if Label_eSII == True:
   aux_list.append(('eSII_6725', float))
if Label_SII_6716 == True:
   aux_list.append(('SII_6716', float))
if Label_eSII_6716 == True:
   aux_list.append(('eSII_6716', float))
if Label_SII_6731 == True:
   aux_list.append(('SII_6731', float))
if Label_eSII_6731 == True:
   aux_list.append(('eSII_6731', float))
if Label_SIII_9069 == True:
   aux_list.append(('SIII_9069', float))
if Label_eSIII_9069 == True:
   aux_list.append(('eSIII_9069', float))
if Label_SIII_9532 == True:
   aux_list.append(('SIII_9532', float))
if Label_eSIII_9532 == True:
   aux_list.append(('eSIII_9532', float))
if Label_HeI_4471 == True:
   aux_list.append(('HeI_4471', float))
if Label_eHeI_4471 == True:
   aux_list.append(('eHeI_4471', float))
if Label_HeI_5876 == True:
   aux_list.append(('HeI_5876', float))
if Label_eHeI_5876 == True:
   aux_list.append(('eHeI_5876', float))
if Label_HeI_6678 == True:
   aux_list.append(('HeI_6678', float))
if Label_eHeI_6678 == True:
   aux_list.append(('eHeI_6678', float))
if Label_HeII_4686 == True:
   aux_list.append(('HeII_4686', float))
if Label_eHeII_4686 == True:
   aux_list.append(('eHeII_4686', float))
if Label_ArIV_4740 == True:
   aux_list.append(('ArIV_4740', float))
if Label_eArIV_4740 == True:
   aux_list.append(('eArIV_4740', float))
if Label_ArIII_7135 == True:
   aux_list.append(('ArIII_7135', float))
if Label_eArIII_7135 == True:
   aux_list.append(('eArIII_7135', float))
if Label_NII_6584 == True:
   aux_list.append(('NII_6584', float))
if Label_eNII_6584 == True:
   aux_list.append(('eNII_6584', float))

aux_list.append(('OH', float))
aux_list.append(('eOH', float))
if param == 2:
   aux_list.append(('f_abs', float))
   aux_list.append(('ef_abs', float))
else:
   aux_list.append(('Teff', float))
   aux_list.append(('eTeff', float))
aux_list.append(('logU', float))
aux_list.append(('elogU', float))
output = np.zeros(input1.size, dtype=aux_list)

output['ID'] = Names
if Label_CIV == True:
   output['CIV_1549'] = CIV_1549
if Label_eCIV == True:
   output['eCIV_1549'] = eCIV_1549
if Label_CIII == True:
   output['CIII_1909'] = CIII_1909
if Label_eCIII == True:
   output['eCIII_1909'] = eCIII_1909
if Label_OII == True:
   output['OII_3727'] = OII_3727
if Label_eOII == True:
   output['eOII_3727'] = eOII_3727
if Label_OIII_4959 == True:
   output['OIII_4959'] = OIII_4959
if Label_eOIII_4959 == True:
   output['eOIII_4959'] = eOIII_4959
if Label_OIII_5007 == True:
   output['OIII_5007'] = OIII_5007
if Label_eOIII_5007 == True:
   output['eOIII_5007'] = eOIII_5007
if Label_HeI_4471 == True:
   output['HeI_4471'] = HeI_4471
if Label_eHeI_4471 == True:
   output['eHeI_4471'] = eHeI_4471
if Label_HeI_5876 == True:
   output['HeI_5876'] = HeI_5876
if Label_eHeI_5876 == True:
   output['eHeI_5876'] = eHeI_5876
if Label_HeI_6678 == True:
   output['HeI_6678'] = HeI_6678
if Label_eHeI_6678 == True:
   output['eHeI_6678'] = eHeI_6678
if Label_HeII_4686 == True:
   output['HeII_4686'] = HeII_4686
if Label_eHeII_4686 == True:
   output['eHeII_4686'] = eHeII_4686
if Label_SII == True:
   output['SII_6725'] = SII_6725
if Label_eSII == True:
   output['eSII_6725'] = eSII_6725
if Label_SII_6716 == True:
   output['SII_6716'] = SII_6716
if Label_eSII_6716 == True:
   output['eSII_6716'] = eSII_6716
if Label_SII_6731 == True:
   output['SII_6731'] = SII_6731
if Label_eSII_6731 == True:
   output['eSII_6731'] = eSII_6731
if Label_SIII_9069 == True:
   output['SIII_9069'] = SIII_9069
if Label_eSIII_9069 == True:
   output['eSIII_9069'] = eSIII_9069
if Label_SIII_9532 == True:
   output['SIII_9532'] = SIII_9532
if Label_eSIII_9532 == True:
   output['eSIII_9532'] = eSIII_9532
if Label_ArIV_4740 == True:
   output['ArIV_4740'] = ArIV_4740
if Label_eArIV_4740 == True:
   output['eArIV_4740'] = eArIV_4740
if Label_ArIII_7135 == True:
   output['ArIII_7135'] = ArIII_7135
if Label_eArIII_7135 == True:
   output['eArIII_7135'] = eArIII_7135
if Label_NII_6584 == True:
   output['NII_6584'] = NII_6584
if Label_eNII_6584 == True:
   output['eNII_6584'] = eNII_6584


################################################
###### ESTIMATIONS OF PHYSICAL PARAMETERS ######
################################################

print ('Reading grids ....')
print ('')
print ('')
print ('---------------------------------------')
if param == 1:
   print( '(%)   ID.   12+log(O/H)  T_eff(K)    log(U)')
else:
   print( '(%)   ID     12+log(O/H)  f_abs       log(U)')

print ('---------------------------------------')


# Beginning of loop of calculation
count = 0
for tab in range(0,len(input1),1):
   count += 1
   Teff_mc = []
   logU_mc = []
   eTeff_mc = []
   elogU_mc = []
   if param == 1:
      label_t = 'Teff'
      missing = 0
   else:
      label_t = 'f_abs'
      missing = -10
   for monte in range(n):
      CIV_1549_obs = perturb(CIV_1549[tab],eCIV_1549[tab])
      CIII_1909_obs = perturb(CIII_1909[tab],eCIII_1909[tab])
      OII_3727_obs = perturb(OII_3727[tab],eOII_3727[tab])
      OIII_4959_obs = perturb(OIII_4959[tab],eOIII_4959[tab])
      OIII_5007_obs = perturb(OIII_5007[tab],eOIII_5007[tab])
      SII_6725_obs = perturb(SII_6725[tab],eSII_6725[tab])
      SII_6716_obs = perturb(SII_6716[tab],eSII_6716[tab])
      SII_6731_obs = perturb(SII_6731[tab],eSII_6731[tab])
      SIII_9069_obs = perturb(SIII_9069[tab],eSIII_9069[tab])
      SIII_9532_obs = perturb(SIII_9532[tab],eSIII_9532[tab])
      HeI_4471_obs = perturb(HeI_4471[tab],eHeI_4471[tab])
      HeI_5876_obs = perturb(HeI_5876[tab],eHeI_5876[tab])
      HeI_6678_obs = perturb(HeI_6678[tab],eHeI_6678[tab])
      HeII_4686_obs = perturb(HeII_4686[tab],eHeII_4686[tab])
      ArIV_4740_obs = perturb(ArIV_4740[tab],eArIV_4740[tab])
      ArIII_7135_obs = perturb(ArIII_7135[tab],eArIII_7135[tab])
      NII_6584_obs = perturb(NII_6584[tab],eNII_6584[tab])
      if OIII_4959_obs > 0:
         if OIII_5007_obs > 0:
            OIII_5007_obs = (OIII_5007_obs+OIII_4959_obs)/(1.+1./3.)
         else:
            OIII_5007_obs = 3.*OIII_4959_obs
      if SIII_9532_obs > 0:
         if SIII_9069_obs > 0:
            SIII_9069_obs = (SIII_9069_obs+SIII_9532_obs)/3.44
         else:
            SIII_9069_obs = SIII_9532_obs/2.44
      if SII_6725_obs == 0 and SII_6716_obs > 0 and SII_6731_obs > 0:
         SII_6725_obs = SII_6716_obs+SII_6731_obs
      diagnostics = []
      helium = []
      if CIII_1909_obs > 0 and CIV_1549_obs > 0:
         diagnostics.append(('CIII_1909','CIV_1549',np.log10(CIII_1909_obs/CIV_1549_obs)))
      if OII_3727_obs > 0 and OIII_5007_obs > 0:
         diagnostics.append(('OII_3727','OIII_5007',np.log10(OII_3727_obs/OIII_5007_obs)))
      if SII_6725_obs > 0 and SIII_9069_obs > 0:
         diagnostics.append(('SII_671731','SIII_9069',np.log10(SII_6725_obs/SIII_9069_obs)))
      if SII_6725_obs > 0 and OIII_5007_obs > 0 and OII_3727_obs == 0:
         diagnostics.append(('SII_671731','OIII_5007',np.log10(SII_6725_obs/OIII_5007_obs)))
      if SII_6725_obs > 0 and ArIII_7135_obs > 0 and SIII_9069_obs == 0:
         diagnostics.append(('SII_671731','ArIII_7135',np.log10(SII_6725_obs/ArIII_7135_obs)))
      if ArIII_7135_obs > 0 and ArIV_4740_obs > 0:
         diagnostics.append(('ArIII_7135','ArIV_4740',np.log10(ArIII_7135_obs/ArIV_4740_obs)))
      if NII_6584_obs > 0 and OIII_5007_obs > 0:
         diagnostics.append(('NII_6584','OIII_5007',np.log10(NII_6584_obs/OIII_5007_obs)))
      if NII_6584_obs > 0 and SIII_9069_obs > 0:
         diagnostics.append(('NII_6584','SIII_9069',np.log10(NII_6584_obs/SIII_9069_obs)))
      if NII_6584_obs > 0 and ArIII_7135_obs > 0:
         diagnostics.append(('NII_6584','ArIII_7135',np.log10(NII_6584_obs/ArIII_7135_obs)))
      if HeI_4471_obs > 0 and HeII_4686_obs > 0:
         helium.append(('HeI_4471','HeII_4686',np.log10(HeI_4471_obs/HeII_4686_obs)))
      if HeI_5876_obs > 0 and HeII_4686_obs > 0:
         helium.append(('HeI_5876','HeII_4686',np.log10(HeI_5876_obs/HeII_4686_obs)))
      if HeI_6678_obs > 0 and HeII_4686_obs > 0:
         helium.append(('HeI_6678','HeII_4686',np.log10(HeI_6678_obs/HeII_4686_obs)))
      if len(diagnostics)+bool(helium) < 2:
         continue
      if logOH[tab] > 0:
         OH = np.random.normal(logOH[tab],max(elogOH[tab],0.))
         grid_T = metallicity_grid(grid,OH,label_t)
      else:
         grid_T = grid
      result = fit_grid(grid_T,diagnostics,helium,label_t,HeII_4686_obs)
      if result is None:
         continue
      Teff,logU,eTeff,elogU = result
      if inter == 1:
         if param == 1:
            steps = 10
         else:
            steps = 20
         igrid = interpolate(grid_T,label_t,Teff-1.1*eTeff,Teff+1.1*eTeff,steps,param)
         igrid = interpolate(igrid,'logUsp',logU-elogU-0.25,logU+elogU+0.25,10,param)
         result = fit_grid(igrid,diagnostics,helium,label_t,HeII_4686_obs)
         if result is not None:
            Teff,logU,eTeff,elogU = result
      Teff_mc.append(Teff)
      logU_mc.append(logU)
      eTeff_mc.append(eTeff)
      elogU_mc.append(elogU)
   OHf = logOH[tab]
   eOHf = elogOH[tab]
   if Teff_mc:
      Tefff = np.mean(Teff_mc)
      eTefff = np.hypot(np.std(Teff_mc),np.mean(eTeff_mc))
      logUf = np.mean(logU_mc)
      elogUf = np.hypot(np.std(logU_mc),np.mean(elogU_mc))
   else:
      Tefff = missing
      eTefff = 0
      logUf = 0
      elogUf = 0

   OHffs.append(OHf)
   eOHffs.append(eOHf)
   Teffs.append(Tefff)
   eTeffs.append(eTefff)
   logUffs.append(logUf)
   elogUffs.append(elogUf)  

   ##################################
   # Displaying results in terminal #
   ##################################
   
   if input0.size == 1 and tab==0: continue

   if param == 2:
      print (round(100*(count)/float(len(input1)),1),'%','',Names[tab], round(OHf,2), round(eOHf,2), round(Tefff,2),round(eTefff,2),round(logUf,2),round(elogUf,2)) 
   else:
      print (round(100*(count)/float(len(input1)),1),'%','',Names[tab], round(OHf,2), round(eOHf,2), 100*int(Tefff/100),100*int(eTefff/100),round(logUf,2),round(elogUf,2)) 


####################################################
###### OUTPUT FORMAT AND INFORMATION: RESULTS ######
####################################################

output['OH'] = OHffs
output['eOH'] = eOHffs
if param == 1:
   output['Teff'] = Teffs
   output['eTeff'] = eTeffs
else:
   output['f_abs'] = Teffs
   output['ef_abs'] = eTeffs
output['logU'] = logUffs
output['elogU'] = elogUffs


if input0.size == 1:  output = np.delete(output,obj=1,axis=0)

output_name = os.path.splitext(input00)[0]+'_hcm-output.dat'
if os.path.exists(output_name):
   output_name = os.path.splitext(output_name)[0]+'_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f')+'.dat'
lineas_header = [ 'Date: '+datetime.now().isoformat(timespec='seconds'),' HII-CHI-mistry-Teff v.5.6 output file', 'Input file:'+input00,'Iterations for MonteCarlo: '+str(n),'Used models: '+sed_type, 'Library file used : '+file_lib, '']

line_label = '{:10}  '.format(output.dtype.names[0])
for ind2 in range(1, len(output.dtype.names)-6):
   line_label += '{:10}  '.format(output.dtype.names[ind2])

if param == 1:
   line_label += '{:10}   {:10}   {:10}   {:10}   {:10}   {:10}'.format('O/H',    'eO/H',  'Teff' ,   'eTeff' , 'logU',   'elogU')
else:
   line_label += '{:10}   {:10}   {:10}   {:10}   {:10}   {:10}'.format('O/H',    'eO/H',  'f_abs' ,   'ef_abs' , 'logU',   'elogU')

lineas_header.append(line_label)
header = '\n'.join(lineas_header)
if param == 1:
   np.savetxt(output_name,output,fmt=' '.join(['%s']*1+['%.3f']*(len(output.dtype.names)-7)+['%.2f']*2+['%i']*2+['%.2f']*2), header=header)
else:
   np.savetxt(output_name,output,fmt=' '.join(['%s']*1+['%.3f']*(len(output.dtype.names)-7)+['%.2f']*2+['%.2f']*2+['%.2f']*2), header=header)

lines_stor = []
with open(output_name, 'r+') as output_file:
   for line in output_file:
      lines_stor.append(line)

file_overwrite = open(output_name, 'r+')
file_overwrite.seek(0)
for line_n in lines_stor:  
   if line_n[0] == '#' and line_n[2:4] == 'ID':
      file_overwrite.write(line_n[2:])
   else:
      file_overwrite.write(line_n)
file_overwrite.truncate()   
file_overwrite.close()

print ('-------------------------------------------------')
print ('Results are stored in ' + output_name)
print ('-------------------------------------------------')


#############################################
###### INFORMATION AND CONTACT DETAILS ######
#############################################

# Enrique Perez-Montero, epm@iaa.es
# Borja Perez-Diaz, bperez@iaa.es


#################
###### END ######
#################

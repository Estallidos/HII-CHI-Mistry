# Filename: HCm-Teff-IR_v3.1.py

#####################
###### IMPORTS ######
#####################

import string
import numpy as np
import sys
import os
import traceback
from datetime import datetime
sys.stderr = open('errorlog.txt', 'w')


#######################
###### FUNCTIONS ######
#######################

#Function for interpolation of grids
def interpolate(grid,z,zmin,zmax,n,param):
   if param == 1:
      label_t = 'T_eff'
   else:
      label_t = 'a_ox'
   fixed = [name for name in ('12logOH', label_t, 'logU') if name != z]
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
   num = sum(grid[col] for col in numerator)
   den = grid[denominator]
   valid = (num > 0) & (den > 0)
   for col in numerator:
      valid &= grid[col] > 0
   chi = np.full(len(grid),100.)
   chi[valid] = (np.log10(num[valid]/den[valid])-observed)**2/max(abs(observed),1e-5)
   return chi


def diagnostics_for(flux,param):
   def group(numerators,denominators):
      ratios = []
      for numerator in numerators:
         for denominator in denominators:
            if all(flux[col] > 0 for col in numerator) and flux[denominator] > 0:
               ratios.append((numerator,denominator,np.log10(sum(flux[col] for col in numerator)/flux[denominator])))
      return ratios
   if param == 1:
      groups = [group([('ArII_7m',)],['ArIII_9m']),group([('NeII_12m',)],['NeIII_15m']),group([('SIII_18m',),('SIII_33m',)],['SIV_10m']),group([('NII_122m',),('NII_205m',)],['NIII_57m'])]
   else:
      ar = group([('ArII_7m','ArIII_9m')],['ArV_8m','ArV_13m'])
      if not ar:
         ar = group([('ArIII_9m',)],['ArV_8m','ArV_13m'])
      ne = group([('NeII_12m','NeIII_15m')],['NeV_14m','NeV_24m'])
      if not ne:
         ne = group([('NeIII_15m',)],['NeV_14m','NeV_24m'])
      ox = group([('OIII_52m',),('OIII_88m',)],['OIV_26m'])
      if not ox:
         ox = group([('SIII_18m','SIV_10m'),('SIII_33m','SIV_10m')],['OIV_26m'])
      groups = [ar,ne,ox]
   return [group for group in groups if group]


def fit_grid(grid,diagnostics,label_t):
   if len(grid) == 0 or len(diagnostics) < 2:
      return None
   chi2 = np.zeros(len(grid))
   for group in diagnostics:
      chi2 += np.mean([diagnostic_chi(grid,ratio)**2 for ratio in group],axis=0)
   weights = 1./np.maximum(chi2,1e-24)
   T = np.average(grid[label_t],weights=weights)
   U = np.average(grid['logU'],weights=weights)
   eT = np.sqrt(np.average((grid[label_t]-T)**2,weights=weights))
   eU = np.sqrt(np.average((grid['logU']-U)**2,weights=weights))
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
print ('This is HII-CHI-mistry-Teff-IR v. 3.1')
print (' See Perez-Montero et al (2024) for details')
print ( ' Insert the name of your input text file with all or some of the following columns:')
print ('')
print ('12+log(O/H)')
print ('[ArII] 7.0m')
print ('[ArV] 7.9m')
print ('[ArIII] 9.0m')
print ('[SIV] 10.5m')
print ('[NeII] 12.8m')
print ('[ArV] 13.1m')
print ('[NeV] 14.3m')
print ('[NeIII] 15.5m')
print ('[SIII] 18.7m')
print ('[NeV] 24.3m')
print ('[OIV] 25.9m')
print ('[SIII] 33.7m')
print ('[OIII] 52m')
print ('[NIII] 57m')
print ('[OIII] 88m') 
print ('[NII] 122m')
print ('[NII] 205m')
print ('')
print ('in arbitrary units or 0 for missing information')
print ('with their corresponding labels and errors.')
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
try:
   n_comments = 0
   with open(input00,'r') as file:
      for line in file:
         if line.lstrip().startswith('#') or not line.strip():
            n_comments += 1
         else:
            break
   input0 = np.genfromtxt(input00,dtype=None,names=True,encoding='ascii',skip_header=n_comments)
   print ('The input file is:'+input00)
except Exception:
   traceback.print_exc()
   print ('Input file error: It does not exist or has wrong format')
   sys.exit(1)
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
print ('The number of iterations for MonteCarlo simulation is: ',n)
print ('')

#############################################
###### NON INTERACTIVE OR INTERACTIVE CODE ######
#############################################

interactive = True #Change this value to False to run the code in non-interactive mode

#Questions (inputs fromt terminal)
question1 = interactive #Question for Teff or alpha_ox calculation
question2 = interactive #For Teff question for the grids of models
question3 = interactive #For Teff question for the geometry of photoionization models
question4 = interactive #For alpha question for the fraction of free electrons
question5 = interactive #For alpha question for the presence of dust
question6 = interactive #Question to use or not interpolation for the grids

#Set values to operate
if question1 == False:
   param = 2 #Choose (1) Teff calculation or (2) alpha_OX calculation in AGN
if question2 == False:
   sed = 2 #Choose grid of models: (1) WM-Basic  (30-60 kK); (2) WM-Basic  (30-60 kK) and Rauch (80-120 kK) stellar atmospheres; (3) Black body (30-100 kK)
if question3 == False:
   geo = 1 #Choose value for the geometry: (1) Plane-parallel geometry; (2) Spherical geometry
if question4 == False:
   efrac = 2 #Choose fraction of free electrons as stopping criterion: (1) 2%, (2) 98%, or (3) 99.9%
if question5 == False:
   grains = 1 #Choose (1) presence or (2) absence of dust
if question6 == False:
   inter = 0 #Choose value to perform interpolation: (0) no interpolation; (1) interpolation.  Replace value for the given option

   
#############################################
###### SELECTION OF THE GRID OF MODELS ######
#############################################

# Interface with the user
print ('')
print ('')
while question1:
   print ('-------------------------------------------------')
   print ('------------')
   print ('(1) Effective temperature and ionization parameter')
   print ('(2) alpha(OX) AGN power law, T =1.5e5 K, alpha(UV) = -0.5')


   print ('')
   print('-------------------------------------------------')
   if int(sys.version[0]) < 3:
      param = raw_input('Choose derived parameters: ')
   else:
      param = input('Choose derived parameters: ')
   if param == '1' or param == '2': question1 = False

print ('')
if int(param) == 1: 
   while question2:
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

if int(param) == 2:
   sed = 0
   geo = 0
   #FRACTION OF FREE ELECTRONS
   while question4:
      if int(sys.version[0]) < 3:
         efrac = raw_input('Choose stop criterion in the AGN models: [1] 2% free electrons [2] 98% free electrons  [3] 99.9% free electrons: ')
      else:
         efrac = input('Choose stop criterion in the AGN models: [1] 2% free electrons [2] 98% free electrons  [3]  99.9% free electrons:  ')
      if efrac == '1' or efrac == '2' or efrac == '3': question4 = False

   #Presence or absence of dust in the models

   while question5:
      if int(sys.version[0]) < 3:
         grains = raw_input('Choose AGN models with [1] or without [2] dust grains: ')
      else:
         grains = input('Choose AGN models with [1] or without [2] dust grains:  ')
      if grains == '1' or grains == '2': question5 = False

   print ('')



while question6:
   if int(sys.version[0]) < 3:
      inter = raw_input('Choose models [0] No interpolated [1] Interpolated: ')
   else:
      inter = input('Choose models [0] No interpolated [1] Interpolated: ')
   if inter == '0' or inter == '1': question6 = False
print ('')


param = int(param)
sed = int(sed)
geo = int(geo)
inter = int(inter)
if param == 2:
   efrac = int(efrac)
   grains = int(grains)



if param == 1 and geo==1 and sed == 1:
   bin = 99
   file_lib = 'C17_WMb-IR_Teff_30-60_pp.dat'
   #Counting comments:
   n_comments = 0
   with open('Libraries_teff-IR/'+file_lib, 'r') as file:
      for line in file:
         if line[0] == '#':
            n_comments += 1
   grid_aux = np.genfromtxt('Libraries_teff-IR/'+file_lib,dtype=None,names=True, encoding = 'ascii', skip_header=n_comments)
   if inter == 0:
      sed_type = 'WM-Basic stellar atmosphere. Plane-parallel geometry. Not interpolated'
      print ('Teff and U calculation using WM-Basic models with plane-paralell geometry and non-interpolation')
   elif inter == 1:
      sed_type = 'WM-Basic stellar atmosphere. Plane-parallel geometry. Interpolated'
      print ('Teff and U calculation using WM-Basic models with plane-paralell geometry and interpolation')
elif param == 1 and geo==2 and sed == 1:
   bin = 99
   file_lib = 'C17_WMb-IR_Teff_30-60_sph.dat'
   #Counting comments:
   n_comments = 0
   with open('Libraries_teff-IR/'+file_lib, 'r') as file:
      for line in file:
         if line[0] == '#':
            n_comments += 1
   grid_aux = np.genfromtxt('Libraries_teff-IR/'+file_lib,dtype=None,names=True, encoding = 'ascii', skip_header=n_comments)
   if inter == 0:
      sed_type = 'WM-Basic stellar atmosphereSpherical geometry. Not interpolated'
      print ('Teff and U calculation using WM-Basic models with spherical geometry and non-interpolation')
   elif inter == 1:
      sed_type = 'WM-Basic stellar atmosphere. Spherical geometry. Interpolated'
      print ('Teff and U calculation using WM-Basic models with spherical geometry and interpolation')

elif param == 1 and geo==1 and sed == 2:
   bin = 132
   file_lib = 'C17_WMb+Rauch-IR_Teff_30-120_pp.dat'
   #Counting comments:
   n_comments = 0
   with open('Libraries_teff-IR/'+file_lib, 'r') as file:
      for line in file:
         if line[0] == '#':
            n_comments += 1
   grid_aux = np.genfromtxt('Libraries_teff-IR/'+file_lib,dtype=None,names=True, encoding = 'ascii', skip_header=n_comments)
   if inter == 0:
      sed_type = 'WM-Basic and Rauch stellar atmosphere. Plane-parallel geometry. Not interpolated'
      print ('Teff and U calculation using WM-Basic and Rauch models with plane-parallel geometry and non-interpolation')
   elif inter == 1:
      sed_type = 'WM-Basic and Rauch stellar atmosphere. Plane-parallel geometry. Interpolated'
      print ('Teff and U calculation using WM-Basic and Rauch models with plane-parallel geometry and interpolation')
elif param == 1 and geo==2 and sed == 2:
   bin = 132
   file_lib = 'C17_WMb+Rauch-IR_Teff_30-120_sph.dat'
   #Counting comments:
   n_comments = 0
   with open('Libraries_teff-IR/'+file_lib, 'r') as file:
      for line in file:
         if line[0] == '#':
            n_comments += 1
   grid_aux = np.genfromtxt('Libraries_teff-IR/'+file_lib,dtype=None,names=True, encoding = 'ascii', skip_header=n_comments)
   if inter == 0:
      sed_type = 'WM-Basic  and Rauch stellar atmosphereSpherical geometry. Not interpolated'
      print ('Teff and U calculation using WM-Basic and Rauch models with spherical geometry and non-interpolation')
   elif inter == 1:
      sed_type = 'WM-Basic and Rauch stellar atmosphere. Spherical geometry. Interpolated'
      print ('Teff and U calculation using WM-Basic and Rauch models with spherical geometry and interpolation')

elif param == 1 and geo==1 and sed == 3:
   bin = 143
   file_lib = 'C17_bb-IR_Teff_30-100_pp.dat'
   #Counting comments:
   n_comments = 0
   with open('Libraries_teff-IR/'+file_lib, 'r') as file:
      for line in file:
         if line[0] == '#':
            n_comments += 1
   grid_aux = np.genfromtxt('Libraries_teff-IR/'+file_lib,dtype=None,names=True, encoding = 'ascii', skip_header=n_comments)
   if inter == 0:
      sed_type = 'Black body. Plane-parallel geometry. Not interpolated'
      print ('Teff and U calculation using black body models with plane-parallel geometry and non-interpolation')
   elif inter == 1:
      sed_type = 'Black body. Plane-parallel geometry. Interpolated'
      print ('Teff and U calculation using black body models with plane-parallel geometry and interpolation')
elif param == 1 and geo==2 and sed == 3:
   bin = 143
   file_lib = 'C17_bb-IR_Teff_30-100_sph.dat'
   #Counting comments:
   n_comments = 0
   with open('Libraries_teff-IR/'+file_lib, 'r') as file:
      for line in file:
         if line[0] == '#':
            n_comments += 1
   grid_aux = np.genfromtxt('Libraries_teff-IR/'+file_lib,dtype=None,names=True, encoding = 'ascii', skip_header=n_comments)
   if inter == 0:
      sed_type = 'Black body. spherical geometry. Not interpolated'
      print ('Teff and U calculation using black body models with spherical geometry and non-interpolation')
   elif inter == 1:
      sed_type = 'Black body. spherical geometry. Interpolated'
      print ('Teff and U calculation using black body models with spehrical geometry and interpolation')

elif param  == 2 and efrac == 2 and grains == 1:
   sed_type = 'Double composite AGN and free electron fraction = 98% with dust grains. '
   bin = 78
   file_lib = 'C17_agn_IR_efrac098.dat'
   #Counting comments:
   n_comments = 0
   with open('Libraries_teff-IR/'+file_lib, 'r') as file:
      for line in file:
         if line[0] == '#':
            n_comments += 1
   grid_aux = np.genfromtxt('Libraries_teff-IR/'+file_lib,dtype=None,names=True, encoding = 'ascii', skip_header=n_comments)
   print ('a(OX) and U calculation using AGN models with 98% free electrons with dust grains')

elif param  == 2 and efrac == 1 and grains == 1:
   sed_type = 'Double composite AGN and free electron fraction = 2% with dust grains. '
   bin = 78
   file_lib = 'C17_agn_IR_efrac002.dat'
   #Counting comments:
   n_comments = 0
   with open('Libraries_teff-IR/'+file_lib, 'r') as file:
      for line in file:
         if line[0] == '#':
            n_comments += 1
   grid_aux = np.genfromtxt('Libraries_teff-IR/'+file_lib,dtype=None,names=True, encoding = 'ascii', skip_header=n_comments)
   print ('a(OX) and U calculation using AGN models with 2% free electrons with dust grains')


elif param  == 2 and efrac == 3 and grains == 1:
   sed_type = 'Double composite AGN and free electron fraction = 99.9% with dust grains. '
   bin = 78
   file_lib = 'C17_agn_IR_efrac0999.dat'
   #Counting comments:
   n_comments = 0
   with open('Libraries_teff-IR/'+file_lib, 'r') as file:
      for line in file:
         if line[0] == '#':
            n_comments += 1
   grid_aux = np.genfromtxt('Libraries_teff-IR/'+file_lib,dtype=None,names=True, encoding = 'ascii', skip_header=n_comments)
   print ('a(OX) and U calculation using AGN models with 99.9% free electrons with dust grains')

elif param  == 2 and efrac == 2 and grains == 2:
   sed_type = 'Double composite AGN and free electron fraction = 98% without dust grains. '
   bin = 78
   file_lib = 'C17_agn_IR_efrac098_nograins.dat'
   #Counting comments:
   n_comments = 0
   with open('Libraries_teff-IR/'+file_lib, 'r') as file:
      for line in file:
         if line[0] == '#':
            n_comments += 1
   grid_aux = np.genfromtxt('Libraries_teff-IR/'+file_lib,dtype=None,names=True, encoding = 'ascii', skip_header=n_comments)
   print ('a(OX) and U calculation using AGN models with 98% free electrons without dust grains')


elif param  == 2 and efrac == 1 and grains == 2:
   sed_type = 'Double composite AGN and free electron fraction = 2% with dust grains. '
   bin = 78
   file_lib = 'C17_agn_IR_efrac002_nograins.dat'
   #Counting comments:
   n_comments = 0
   with open('Libraries_teff-IR/'+file_lib, 'r') as file:
      for line in file:
         if line[0] == '#':
            n_comments += 1
   grid_aux = np.genfromtxt('Libraries_teff-IR/'+file_lib,dtype=None,names=True, encoding = 'ascii', skip_header=n_comments)
   print ('a(OX) and U calculation using AGN models with 2% free electrons without dust grains')

elif param  == 2 and efrac == 3 and grains == 2:
   sed_type = 'Double composite AGN and free electron fraction = 99.9% without dust grains. '
   bin = 78
   file_lib = 'C17_agn_IR_efrac0999_nograins.dat'
   #Counting comments:
   n_comments = 0
   with open('Libraries_teff-IR/'+file_lib, 'r') as file:
      for line in file:
         if line[0] == '#':
            n_comments += 1
   grid_aux = np.genfromtxt('Libraries_teff-IR/'+file_lib,dtype=None,names=True, encoding = 'ascii', skip_header=n_comments)
   print ('a(OX) and U calculation using AGN models with 99.9% free electrons without dust grains')
############################################
###### SUMMARY OF THE GRID OF MODELS ######
###########################################

#Final grid: no limitations
if param == 2:
   if inter == 1:
      sed_type += ' Interpolated.'
   else:
      sed_type += ' Not interpolated.'
grid = grid_aux
if n < 1:
   raise ValueError("Monte Carlo iterations must be positive")
print ('-------------------------------------------------')
print ('Summary of the models')
print ('---------------------')
print(' ')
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
Label_SIV = False
Label_eSIV = False
Label_NeII = False
Label_eNeII = False
Label_NeV_14m = False
Label_eNeV_14m = False
Label_NeV_24m = False
Label_eNeV_24m = False
Label_NeIII = False
Label_eNeIII = False
Label_SIII_18m = False
Label_eSIII_18m = False
Label_OIV = False
Label_eOIV = False
Label_SIII_33m = False
Label_eSIII_33m = False
Label_OIII_52m = False
Label_eOIII_52m = False
Label_NIII = False
Label_eNIII = False
Label_OIII_88m = False
Label_eOIII_88m = False
Label_NII_122m = False
Label_eNII_122m = False
Label_NII_205m = False
Label_eNII_205m = False
Label_ArII = False
Label_eArII = False
Label_ArIII = False
Label_eArIII = False
Label_ArV_8m = False
Label_eArV_8m = False
Label_ArV_13m = False
Label_eArV_13m = False


for col in range(0,len(input1.dtype.names),1):
   if input1.dtype.names[col] == 'ID':
      Label_ID = True
   if input1.dtype.names[col] == '12logOH':
      Label_OH = True
   if input1.dtype.names[col] == 'e12logOH':
      Label_eOH = True
   if input1.dtype.names[col] == 'SIV_10m':
      Label_SIV = True
   if input1.dtype.names[col] == 'eSIV_10m':
      Label_eSIV = True
   if input1.dtype.names[col] == 'NeII_12m':
      Label_NeII = True
   if input1.dtype.names[col] == 'eNeII_12m':
      Label_eNeII = True
   if input1.dtype.names[col] == 'NeV_14m':
      Label_NeV_14m = True
   if input1.dtype.names[col] == 'eNeV_14m':
      Label_eNeV_14m = True
   if input1.dtype.names[col] == 'NeV_24m':
      Label_NeV_24m = True
   if input1.dtype.names[col] == 'eNeV_24m':
      Label_eNeV_24m = True
   if input1.dtype.names[col] == 'NeIII_15m':
      Label_NeIII = True
   if input1.dtype.names[col] == 'eNeIII_15m':
      Label_eNeIII = True
   if input1.dtype.names[col] == 'SIII_18m':
      Label_SIII_18m = True
   if input1.dtype.names[col] == 'eSIII_18m':
      Label_eSIII_18m = True
   if input1.dtype.names[col] == 'OIV_26m':
      Label_OIV = True
   if input1.dtype.names[col] == 'eOIV_26m':
      Label_eOIV = True
   if input1.dtype.names[col] == 'SIII_33m':
      Label_SIII_33m = True
   if input1.dtype.names[col] == 'eSIII_33m':
      Label_eSIII_33m = True
   if input1.dtype.names[col] == 'OIII_52m':
      Label_OIII_52m = True
   if input1.dtype.names[col] == 'eOIII_52m':
      Label_eOIII_52m = True
   if input1.dtype.names[col] == 'NIII_57m':
      Label_NIII = True
   if input1.dtype.names[col] == 'eNIII_57m':
      Label_eNIII = True
   if input1.dtype.names[col] == 'OIII_88m':
      Label_OIII_88m = True
   if input1.dtype.names[col] == 'eOIII_88m':
      Label_eOIII_88m = True
   if input1.dtype.names[col] == 'NII_122m':
      Label_NII_122m = True
   if input1.dtype.names[col] == 'eNII_122m':
      Label_eNII_122m = True
   if input1.dtype.names[col] == 'NII_205m':
      Label_NII_205m = True
   if input1.dtype.names[col] == 'eNII_205m':
      Label_eNII_205m = True
   if input1.dtype.names[col] == 'ArII_7m':
      Label_ArII = True
   if input1.dtype.names[col] == 'eArII_7m':
      Label_eArII = True
   if input1.dtype.names[col] == 'ArIII_9m':
      Label_ArIII = True
   if input1.dtype.names[col] == 'eArIII_9m':
      Label_eArIII = True
   if input1.dtype.names[col] == 'ArV_8m':
      Label_ArV_8m = True
   if input1.dtype.names[col] == 'eArV_8m':
      Label_eArV_8m = True
   if input1.dtype.names[col] == 'ArV_13m':
      Label_ArV_13m = True
   if input1.dtype.names[col] == 'eArV_13m':
      Label_eArV_13m = True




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
if Label_SIV == False:
   SIV_10m = np.zeros(input1.size)
else:
   SIV_10m = input1['SIV_10m']
if Label_eSIV == False:
   eSIV_10m = np.zeros(input1.size)
else:
   eSIV_10m = input1['eSIV_10m']
if Label_NeII == False:
   NeII_12m = np.zeros(input1.size)
else:
   NeII_12m = input1['NeII_12m']
if Label_eNeII == False:
   eNeII_12m = np.zeros(input1.size)
else:
   eNeII_12m = input1['eNeII_12m']
if Label_NeV_14m == False:
   NeV_14m = np.zeros(input1.size)
else:
   NeV_14m = input1['NeV_14m']
if Label_eNeV_14m == False:
   eNeV_14m = np.zeros(input1.size)
else:
   eNeV_14m = input1['eNeV_14m']
if Label_NeV_24m == False:
   NeV_24m = np.zeros(input1.size)
else:
   NeV_24m = input1['NeV_24m']
if Label_eNeV_24m == False:
   eNeV_24m = np.zeros(input1.size)
else:
   eNeV_24m = input1['eNeV_24m']
if Label_NeIII == False:
   NeIII_15m = np.zeros(input1.size)
else:
   NeIII_15m = input1['NeIII_15m']
if Label_eNeIII == False:
   eNeIII_15m = np.zeros(input1.size)
else:
   eNeIII_15m = input1['eNeIII_15m']
if Label_SIII_18m == False:
   SIII_18m = np.zeros(input1.size)
else:
   SIII_18m = input1['SIII_18m']
if Label_eSIII_18m == False:
   eSIII_18m = np.zeros(input1.size)
else:
   eSIII_18m = input1['eSIII_18m']
if Label_OIV == False:
   OIV_26m = np.zeros(input1.size)
else:
   OIV_26m = input1['OIV_26m']
if Label_eOIV == False:
   eOIV_26m = np.zeros(input1.size)
else:
   eOIV_26m = input1['eOIV_26m']
if Label_SIII_33m == False:
   SIII_33m = np.zeros(input1.size)
else:
   SIII_33m = input1['SIII_33m']
if Label_eSIII_33m == False:
   eSIII_33m = np.zeros(input1.size)
else:
   eSIII_33m = input1['eSIII_33m']
if Label_OIII_52m == False:
   OIII_52m = np.zeros(input1.size)
else:
   OIII_52m = input1['OIII_52m']
if Label_eOIII_52m == False:
   eOIII_52m = np.zeros(input1.size)
else:
   eOIII_52m = input1['eOIII_52m']
if Label_NIII == False:
   NIII_57m = np.zeros(input1.size)
else:
   NIII_57m = input1['NIII_57m']
if Label_eNIII == False:
   eNIII_57m = np.zeros(input1.size)
else:
   eNIII_57m = input1['eNIII_57m']
if Label_OIII_88m == False:
   OIII_88m = np.zeros(input1.size)
else:
   OIII_88m = input1['OIII_88m']
if Label_eOIII_88m == False:
   eOIII_88m = np.zeros(input1.size)
else:
   eOIII_88m = input1['eOIII_88m']
if Label_NII_122m == False:
   NII_122m = np.zeros(input1.size)
else:
   NII_122m = input1['NII_122m']
if Label_eNII_122m == False:
   eNII_122m = np.zeros(input1.size)
else:
   eNII_122m = input1['eNII_122m']
if Label_NII_205m == False:
   NII_205m = np.zeros(input1.size)
else:
   NII_205m = input1['NII_205m']
if Label_eNII_205m == False:
   eNII_205m = np.zeros(input1.size)
else:
   eNII_205m = input1['eNII_205m']
if Label_ArII == False:
   ArII_7m = np.zeros(input1.size)
else:
   ArII_7m = input1['ArII_7m']
if Label_eArII == False:
   eArII_7m = np.zeros(input1.size)
else:
   eArII_7m = input1['eArII_7m']
if Label_ArIII == False:
   ArIII_9m = np.zeros(input1.size)
else:
   ArIII_9m = input1['ArIII_9m']
if Label_eArIII == False:
   eArIII_9m = np.zeros(input1.size)
else:
   eArIII_9m = input1['eArIII_9m']
if Label_ArV_8m == False:
   ArV_8m = np.zeros(input1.size)
else:
   ArV_8m = input1['ArV_8m']
if Label_eArV_8m == False:
   eArV_8m = np.zeros(input1.size)
else:
   eArV_8m = input1['eArV_8m']
if Label_ArV_13m == False:
   ArV_13m = np.zeros(input1.size)
else:
   ArV_13m = input1['ArV_13m']
if Label_eArV_13m == False:
   eArV_13m = np.zeros(input1.size)
else:
   eArV_13m = input1['eArV_13m']

################################################################
###### OUTPUT FORMAT AND INFORMATION: ONLY EMISSION LINES ######
################################################################

#Creation of output only with information from inputs
aux_list = []
aux_list.append(('ID','U12'))
if Label_ArII == True:
   aux_list.append(('ArII_7m', float))
if Label_eArII == True:
   aux_list.append(('eArII_7m', float))
if Label_ArV_8m == True:
   aux_list.append(('ArV_8m', float))
if Label_eArV_8m == True:
   aux_list.append(('eArV_8m', float))
if Label_ArIII == True:
   aux_list.append(('ArIII_9m', float))
if Label_eArIII == True:
   aux_list.append(('eArIII_9m', float))
if Label_SIV == True:
   aux_list.append(('SIV_10m', float))
if Label_eSIV == True:
   aux_list.append(('eSIV_10m', float))
if Label_NeII == True:
   aux_list.append(('NeII_12m', float))
if Label_eNeII == True:
   aux_list.append(('eNeII_12m', float))
if Label_ArV_13m == True:
   aux_list.append(('ArV_13m', float))
if Label_eArV_13m == True:
   aux_list.append(('eArV_13m', float))
if Label_NeV_14m == True:
   aux_list.append(('NeV_14m', float))
if Label_eNeV_14m == True:
   aux_list.append(('eNeV_14m', float))
if Label_NeIII == True:
   aux_list.append(('NeIII_15m', float))
if Label_eNeIII == True:
   aux_list.append(('eNeIII_15m', float))
if Label_SIII_18m == True:
   aux_list.append(('SIII_18m', float))
if Label_eSIII_18m == True:
   aux_list.append(('eSIII_18m', float))
if Label_NeV_24m == True:
   aux_list.append(('NeV_24m', float))
if Label_eNeV_24m == True:
   aux_list.append(('eNeV_24m', float))
if Label_OIV == True:
   aux_list.append(('OIV_26m', float))
if Label_eOIV == True:
   aux_list.append(('eOIV_26m', float))
if Label_SIII_33m == True:
   aux_list.append(('SIII_33m', float))
if Label_eSIII_33m == True:
   aux_list.append(('eSIII_33m', float))
if Label_OIII_52m == True:
   aux_list.append(('OIII_52m', float))
if Label_eOIII_52m == True:
   aux_list.append(('eOIII_52m', float))
if Label_NIII == True:
   aux_list.append(('NIII_57m', float))
if Label_eNIII == True:
   aux_list.append(('eNIII_57m', float))
if Label_OIII_88m == True:
   aux_list.append(('OIII_88m', float))
if Label_eOIII_88m == True:
   aux_list.append(('eOIII_88m', float))
if Label_NII_122m == True:
   aux_list.append(('NII_122m', float))
if Label_eNII_122m == True:
   aux_list.append(('eNII_122m', float))
if Label_NII_205m == True:
   aux_list.append(('NII_205m', float))
if Label_eNII_205m == True:
   aux_list.append(('eNII_205m', float))


aux_list.append(('OH', float))
aux_list.append(('eOH', float))
aux_list.append(('Teff', float))
aux_list.append(('eTeff', float))
aux_list.append(('logU', float))
aux_list.append(('elogU', float))
output = np.zeros(input1.size, dtype=aux_list)



output['ID'] = Names
if Label_ArII == True:
   output['ArII_7m'] = ArII_7m
if Label_eArII == True:
   output['eArII_7m'] = eArII_7m
if Label_ArV_8m == True:
   output['ArV_8m'] = ArV_8m
if Label_eArV_8m == True:
   output['eArV_8m'] = eArV_8m
if Label_ArIII == True:
   output['ArIII_9m'] = ArIII_9m
if Label_eArIII == True:
   output['eArIII_9m'] = eArIII_9m
if Label_SIV == True:
   output['SIV_10m'] = SIV_10m
if Label_eSIV == True:
   output['eSIV_10m'] = eSIV_10m
if Label_NeII == True:
   output['NeII_12m'] = NeII_12m
if Label_eNeII == True:
   output['eNeII_12m'] = eNeII_12m
if Label_ArV_13m == True:
   output['ArV_13m'] = ArV_13m
if Label_eArV_13m == True:
   output['eArV_13m'] = eArV_13m
if Label_NeV_14m == True:
   output['NeV_14m'] = NeV_14m
if Label_eNeV_14m == True:
   output['eNeV_14m'] = eNeV_14m
if Label_NeIII == True:
   output['NeIII_15m'] = NeIII_15m
if Label_eNeIII == True:
   output['eNeIII_15m'] = eNeIII_15m
if Label_SIII_18m == True:
   output['SIII_18m'] = SIII_18m
if Label_eSIII_18m == True:
   output['eSIII_18m'] = eSIII_18m
if Label_NeV_24m == True:
   output['NeV_24m'] = NeV_24m
if Label_eNeV_24m == True:
   output['eNeV_24m'] = eNeV_24m
if Label_OIV == True:
   output['OIV_26m'] = OIV_26m
if Label_eOIV == True:
   output['eOIV_26m'] = eOIV_26m
if Label_SIII_33m == True:
   output['SIII_33m'] = SIII_33m
if Label_eSIII_33m == True:
   output['eSIII_33m'] = eSIII_33m
if Label_OIII_52m == True:
   output['OIII_52m'] = OIII_52m
if Label_eOIII_52m == True:
   output['eOIII_52m'] = eOIII_52m
if Label_NIII == True:
   output['NIII_57m'] = NIII_57m
if Label_eNIII == True:
   output['eNIII_57m'] = eNIII_57m
if Label_OIII_88m == True:
   output['OIII_88m'] = OIII_88m
if Label_eOIII_88m == True:
   output['eOIII_88m'] = eOIII_88m
if Label_NII_122m == True:
   output['NII_122m'] = NII_122m
if Label_eNII_122m == True:
   output['eNII_122m'] = eNII_122m
if Label_NII_205m == True:
   output['NII_205m'] = NII_205m
if Label_eNII_205m == True:
   output['eNII_205m'] = eNII_205m

################################################
###### ESTIMATIONS OF PHYSICAL PARAMETERS ######
################################################

print ('Reading grids ....')
print ('')
print ('')
print ('---------------------------------------')
if param == 1:
   print( '(%)   ID.   12+log(O/H)  T_eff(K)    log(U)')
elif param == 2:
   print( '(%)   ID     12+log(O/H)  a_ox       log(U)')
print ('---------------------------------------')


# Beginning of loop of calculation
count = 0
for tab in range(0,len(input1),1):
   try:
      count = count + 1
      OH_mc = []
      Teff_mc = []
      logU_mc = []
      eOH_mc = []
      eTeff_mc = []
      elogU_mc = []

      for monte in range(0,n,1):

         flux = {}
         flux['ArII_7m'] = perturb(ArII_7m[tab],eArII_7m[tab])
         flux['ArV_8m'] = perturb(ArV_8m[tab],eArV_8m[tab])
         flux['ArIII_9m'] = perturb(ArIII_9m[tab],eArIII_9m[tab])
         flux['SIV_10m'] = perturb(SIV_10m[tab],eSIV_10m[tab])
         flux['NeII_12m'] = perturb(NeII_12m[tab],eNeII_12m[tab])
         flux['ArV_13m'] = perturb(ArV_13m[tab],eArV_13m[tab])
         flux['NeV_14m'] = perturb(NeV_14m[tab],eNeV_14m[tab])
         flux['NeV_24m'] = perturb(NeV_24m[tab],eNeV_24m[tab])
         flux['NeIII_15m'] = perturb(NeIII_15m[tab],eNeIII_15m[tab])
         flux['SIII_18m'] = perturb(SIII_18m[tab],eSIII_18m[tab])
         flux['OIV_26m'] = perturb(OIV_26m[tab],eOIV_26m[tab])
         flux['SIII_33m'] = perturb(SIII_33m[tab],eSIII_33m[tab])
         flux['OIII_52m'] = perturb(OIII_52m[tab],eOIII_52m[tab])
         flux['NIII_57m'] = perturb(NIII_57m[tab],eNIII_57m[tab])
         flux['OIII_88m'] = perturb(OIII_88m[tab],eOIII_88m[tab])
         flux['NII_122m'] = perturb(NII_122m[tab],eNII_122m[tab])
         flux['NII_205m'] = perturb(NII_205m[tab],eNII_205m[tab])
         diagnostics = diagnostics_for(flux,param)
         if param == 1:
            label_t = 'T_eff'
         else:
            label_t = 'a_ox'
         if logOH[tab] > 0:
            OH = np.random.normal(logOH[tab],max(elogOH[tab],0.001))
            grid_T = metallicity_grid(grid,OH,label_t)
         else:
            grid_T = grid
         result = fit_grid(grid_T,diagnostics,label_t)
         if result is None:
            Teff,logU,eTeff,elogU = 0.,0.,0.,0.
         else:
            Teff,logU,eTeff,elogU = result
            if inter == 1:
               if param == 1:
                  margin = 1000.
               else:
                  margin = 0.02
               igrid = interpolate(grid_T,label_t,Teff-eTeff-margin,Teff+eTeff+margin,10,param)
               igrid = interpolate(igrid,'logU',logU-elogU-0.25,logU+elogU+0.25,10,param)
               refined = fit_grid(igrid,diagnostics,label_t)
               if refined is not None:
                  Teff,logU,eTeff,elogU = refined

         Teff_mc.append(Teff)
         logU_mc.append(logU)
         eTeff_mc.append(eTeff)
         elogU_mc.append(elogU)


      

      if logOH[tab] > 0:
         OHf = logOH[tab]
         eOHf = elogOH[tab]
      else: 
         OHf = 0
         eOHf = 0
      Tefff = np.mean(Teff_mc)
      eTefff = (np.std(Teff_mc)**2 + np.mean(eTeff_mc)**2)**0.5
      logUf = np.mean(logU_mc)
      elogUf = (np.std(logU_mc)**2+np.mean(elogU_mc)**2)**0.5
      
   except Exception:
      traceback.print_exc()
      OHf = 9999
      eOHf = 9999
      Tefff = -9999
      eTefff = -9999
      logUf = 9999
      elogUf = 9999

   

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


output['OH'] = OHffs
output['eOH'] = eOHffs
output['Teff'] = Teffs
output['eTeff'] = eTeffs
output['logU'] = logUffs
output['elogU'] = elogUffs

if input0.size == 1:  output = np.delete(output,obj=1,axis=0)


#np.savetxt('qq',output,fmt='%s')

output_name = os.path.splitext(input00)[0]+'_hcm-output.dat'
if os.path.exists(output_name):
   output_name = os.path.splitext(input00)[0]+'_hcm-output_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f')+'.dat'

lineas_header = [' HII-CHI-mistry-Teff-IR v.3.1 output file', 'Input file:'+input00,'Iterations for MonteCarlo: '+str(n),'Used models: '+sed_type, 'Library file used : '+file_lib, '']

line_label = '{:10}  '.format(output.dtype.names[0])
for ind2 in range(1, len(output.dtype.names)-6):
   line_label += '{:10}  '.format(output.dtype.names[ind2])

if param == 1:
   line_label += '{:10}   {:10}   {:10}   {:10}   {:10}   {:10}'.format( 'O/H',    'eO/H',  'Teff' ,   'eTeff' , 'logU',   'elogU')
   lineas_header.append(line_label)
   header = '\n'.join(lineas_header)
   np.savetxt(output_name,output,fmt=' '.join(['%s']*1+['%.3f']*(len(output.dtype.names)-7)+['%.2f']*2+['%i']*2+['%.2f']*2), header=header)
else:
   line_label += '{:10}   {:10}   {:10}   {:10}   {:10}   {:10}'.format( 'O/H',    'eO/H',  'a_OX' ,   'ea_OX' , 'logU',   'elogU')
   lineas_header.append(line_label)
   header = '\n'.join(lineas_header)
   np.savetxt(output_name,output,fmt=' '.join(['%s']*1+['%.3f']*(len(output.dtype.names)-7)+['%.2f']*6), header=header)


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

print ('________________________________')
print ('Results are stored in ' + output_name)


#############################################
###### INFORMATION AND CONTACT DETAILS ######
#############################################

# Enrique Perez-Montero, epm@iaa.es
# Borja Perez-Diaz, bperez@iaa.es


#################
###### END ######
#################

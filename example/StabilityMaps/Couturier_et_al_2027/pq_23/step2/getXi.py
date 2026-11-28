import numpy as np
from resonantstate.ell_to_3P0R import ell_to_3P0R, Lbdj0


# The two halves of the family of libration centers found in step 1. Both files have 6 header lines and start from the same libration center
left  = np.loadtxt('./LibrationCenters_left.txt',  skiprows = 6) # Towards smaller n1/n2 (direction = -1 in step 1)
right = np.loadtxt('./LibrationCenters_right.txt', skiprows = 6) # Towards larger n1/n2  (direction = 1 in step 1)

# Concatenating both halves by increasing n1/n2 (the left half is reversed) and removing the duplicate points
LibCen = np.concatenate((left[::-1], right))
LibCen = LibCen[np.concatenate(([True], np.any(LibCen[1:] != LibCen[:-1], axis = 1)))]
print(len(LibCen), "libration centers, that is, horizontal pixels of the map")

p = 2
q = 3
G = 4.*np.pi**2
m1 = 1.337103473310441e-5
m2 = 1.4290562159203059e-5
m3 = 2.1684355013014528e-5
mu1 = G*(1. + m1)
mu2 = G*(1. + m2)
mu3 = G*(1. + m3)
beta1 = m1/(1. + m1)
beta2 = m2/(1. + m2)
beta3 = m3/(1. + m3)
N = len(LibCen)

# Periods of the libration centers, from their averaged semi-major axes
T1 = 2.*np.pi*np.sqrt(LibCen[:,8]**3/mu1)
T2 = 2.*np.pi*np.sqrt(LibCen[:,16]**3/mu2)
T3 = 2.*np.pi*np.sqrt(LibCen[:,24]**3/mu3)

# Canonical elliptic coordinates (lbd_j, -vrp_j; Lbd_j, D_j) of the libration centers
phi1 = LibCen[:,6]
phi2 = LibCen[:,14]
phi3 = LibCen[:,22]
lbd1 = phi1/2. + 4.5*phi2 + phi3 # Inverse transformation displayed by Aptidal for the chain 4:6:9
lbd2 = 3.*phi2 + phi3
lbd3 = 2.*phi2 + phi3
g1 = LibCen[:,7] - phi3
g2 = LibCen[:,15] - phi3
g3 = LibCen[:,23] - phi3
Lbd1 = beta1*np.sqrt(mu1*LibCen[:,4])
Lbd2 = beta2*np.sqrt(mu2*LibCen[:,12])
Lbd3 = beta3*np.sqrt(mu3*LibCen[:,20])
D1 = Lbd1*(1. - np.sqrt(1. - LibCen[:,5]**2))
D2 = Lbd2*(1. - np.sqrt(1. - LibCen[:,13]**2))
D3 = Lbd3*(1. - np.sqrt(1. - LibCen[:,21]**2))

# Libration centers in the pendulum model
Sig, sig, Delta_3P0R, Delta_2P1R, Xi = ell_to_3P0R(p, q, m1*np.ones(N), m2*np.ones(N), m3*np.ones(N), T1, T2, T3, lbd1, lbd2, lbd3, verbose = True)
Xi = Xi*np.ones(N) # ell_to_3P0R returns a single Xi if the libration centers have almost the same periods

# B such that Sig = Delta_Phi/B (Eq. 17) and libration frequency lambda = 3*K*B (Eq. 15), at the nominal Lbd_j0 of Sect. 3.1
Lbd0 = np.zeros((N, 3))
for i in range(N):
      Lbd = [beta1*np.sqrt(mu1*LibCen[i,8]), beta2*np.sqrt(mu2*LibCen[i,16]), beta3*np.sqrt(mu3*LibCen[i,24])] # Averaged Lbd_j
      Lbd0[i] = Lbdj0(Lbd, [p, -p-q, q], [beta1**3*mu1**2, beta2**3*mu2**2, beta3**3*mu3**2])
n10 = beta1**3*mu1**2/Lbd0[:,0]**3
n20 = beta2**3*mu2**2/Lbd0[:,1]**3
n30 = beta3**3*mu3**2/Lbd0[:,2]**3
K = p**2*n10/Lbd0[:,0] + (p+q)**2*n20/Lbd0[:,1] + q**2*n30/Lbd0[:,2]
B = np.sqrt(m1*m2*n30*Lbd0[:,2]*np.abs(Xi)/(3.*K))
lambda_lib = 3.*K*B

n1n2 = T2/T1
nu3 = LibCen[:,1]
np.savetxt('./LibCen.txt', np.column_stack((n1n2, nu3, Delta_2P1R, Sig, Xi, B, lambda_lib, lbd1, g1, Lbd1, D1, lbd2, g2, Lbd2, D2, lbd3, g3, Lbd3, D3)), fmt = '%.16g')

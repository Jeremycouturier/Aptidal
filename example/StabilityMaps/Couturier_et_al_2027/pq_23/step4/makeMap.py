import math as m
import numpy as np
import matplotlib.pyplot as py
import matplotlib as mpl

data = np.loadtxt('./diffusion.txt', delimiter = ' ')
n1n2 = np.loadtxt('./n1n2.txt', delimiter = ' ')
n3n2 = np.loadtxt('./n3n2.txt', delimiter = ' ')
n1n2 = n1n2.T
n3n2 = n3n2.T

N1N2 = n1n2[539,:] # n1/n2 on the line of libration centers
print(N1N2[0], N1N2[-1])

p = 2
q = 3
G = 4.*np.pi**2
m0 = 1.
m1 = 1.337103473310441e-5
m2 = 1.4290562159203059e-5
m3 = 2.1684355013014528e-5
epsilon = (m1 + m2 + m3)/m0
beta1 = m0*m1/(m0+m1)
beta2 = m0*m2/(m0+m2)
beta3 = m0*m3/(m0+m3)
mu1 = G*(m0+m1)
mu2 = G*(m0+m2)
mu3 = G*(m0+m3)

factor = 4.

delta     = data[:,0]
B         = data[:,1]
delta_Phi = data[:,2]
dPhi      = data[:,3]
Phi_lc    = data[:,4]
Gamma     = data[:,5]
Upsilon   = data[:,6]

diff_rate = np.delete(data, range(7), 1)
print("pixels =", diff_rate.shape)
diff_rate = np.minimum(diff_rate, 1.e-3 *np.ones(diff_rate.shape))
diff_rate = np.maximum(diff_rate, 1.e-10*np.ones(diff_rate.shape))
diff_rate = np.log10(diff_rate)

n = len(delta)                 #Horizontal size of the figure
N = (diff_rate.shape[1]-1)//2  #Vertical   size of the figure

Sig_delta = np.zeros(2*N + 1)
for i in range(-N, N + 1):
      Sig_delta[i + N] = 2*i*factor/N


D3P0R = Sig_delta
D2P1R = data[:,1]#epsilon**(-2./3.)*((p/(p+1.)*N1N2)**(1./3.) - 1.)

print(D2P1R[0], D2P1R[-1])


######################################################################
#k_js = [(2, -7, 6), (4,-12,9), (6,-17,12)]
#k_js = [(6,-17,12)]
#k_js = [(8,-22,15)]
#k_js = [(4,-8,3)]
#k_js = [(6,-13,6)]
#k_js = [(8,-18,9)]
#k_js = [(2,-9,9)]
#k_js = [(6,-19,15)]
#k_js = [(10,-29,21)]
#k_js = [(6,-11,3)]
#k_js = [(10,-21,9)]
#k_js = [(14,-31,15)]
#k_js = [(2,-11,12)]
#k_js = [(4,-16,15)]
#k_js = [(8,-14,3)]
#k_js = [(2,-13,15)]
#k_js = [(10,-19,6)]
#k_js = [(4,0,-9)]
#k_js = [(14,-31,15)]
#k_js = [(10,-29,21)]
#k_js = [(6,-19,15)]
#k_js = [(4,-16,15)]
#k_js = [(10,-21,9)]
#k_js = [(8,-14,3)]
#k_js = [(2,-1,-3)]
#k_js = [(10,-17,3)]
#k_js = [(2,1,-6)]
#k_js = [(8,-14,3)]
#k_js = [(2,1,-6)]
#kjnj = [np.zeros(diff_rate.T.shape) for i in range(len(k_js))]
#for j in range(diff_rate.shape[1]):
#      for i in range(diff_rate.shape[0]):
#            for z in range(len(k_js)):
#                  k1, k2, k3 = k_js[z]
#                  kjnj[z][j][i] = k1*n1n2[j][i] + k2 + k3*n3n2[j][i]
######################################################################


fig, ax1 = py.subplots()
cmap     = mpl.cm.jet
py.subplots_adjust(left=-0.1, right=0.96, bottom=0.03, top=0.974)

X,Y=np.meshgrid(D2P1R,D3P0R)
ax1.pcolormesh(X, Y, diff_rate.T, cmap=cmap, shading='nearest')

cbar=fig.colorbar(mpl.cm.ScalarMappable(cmap=cmap, norm=mpl.colors.Normalize(np.min(diff_rate), np.max(diff_rate))), ax=ax1, ticks=[-10, -9, -8, -7, -6, -5, -4, -3], location="left", aspect=40, pad=0.004)
cbar.ax.set_yticklabels([r'$<\!10^{-10}$', r'$10^{-9}$', r'$10^{-8}$', r'$10^{-7}$', r'$10^{-6}$', r'$10^{-5}$', r'$10^{-4}$', r'$>\!10^{-3}$'])


cbar.ax.tick_params(labelsize=16)

#######################################################################
#for kj_nj in kjnj:
#      cs=py.contour(X,Y,kj_nj,[0],linewidths=2,colors=['white'],linestyles='solid')
#######################################################################


ax2 = ax1.twiny()
X2, Y2 = np.meshgrid(N1N2,D3P0R)
ax2.pcolormesh(X2, Y2, n1n2, cmap=cmap, shading='nearest', alpha = 0)
x2ticks=[1.5003, 1.503, 1.506, 1.509, 1.512, 1.5158]
x1ticks=[.1, .6, 1.1, 1.6, 2.1, 2.6]
ax2.set_xticks(x2ticks, labels=[r"$1.5003$", r"$1.503$", r"$1.506$", r"$1.509$", r"$1.512$", r"$1.5158$"])
ax1.set_xticks(x1ticks)
ax1.yaxis.tick_right()
ax1.tick_params(axis='both', which='major', labelsize=16)
ax2.tick_params(axis='both', which='major', labelsize=16)
py.xticks(fontsize=16)
py.yticks(fontsize=16)



py.show()




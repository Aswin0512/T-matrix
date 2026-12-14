import numpy as np
import math as ma
import matplotlib.pyplot as plt

def squarehn(lattice_dim,int_strength):
    hdim=lattice_dim**2
    hamiltonian=np.zeros((hdim,hdim),dtype=complex)
    for i in range(lattice_dim):
        for j in range(lattice_dim):
            n1y=(i+1)-(lattice_dim)*ma.floor((i+1)/(lattice_dim))
            n2y=(i-1)-(lattice_dim)*ma.floor((i-1)/(lattice_dim))

            n1x=(j+1)-(lattice_dim)*ma.floor((j+1)/(lattice_dim))
            n2x=(j-1)-(lattice_dim)*ma.floor((j-1)/(lattice_dim))

            
            i1=j+i*(lattice_dim)
            j1=n1x+i*(lattice_dim)
            j2=n2x+i*(lattice_dim)
            j3=j+n1y*(lattice_dim)
            j4=j+n2y*(lattice_dim)

            hamiltonian[i1,j1]=hamiltonian[j1,i1]=2*int_strength
            hamiltonian[i1,j2]=hamiltonian[j2,i1]=2*int_strength
            hamiltonian[i1,j3]=hamiltonian[j3,i1]=2*int_strength
            hamiltonian[i1,j4]=hamiltonian[j4,i1]=2*int_strength

    return hamiltonian
def squarehnk(lattice_dim,int_strength):
    k=np.linspace(-np.pi,np.pi,lattice_dim,endpoint=False)
    kx=k
    ky=k
    hdim=lattice_dim**2
    hamiltonian=np.zeros((hdim,hdim),dtype=complex)
    for i in range(lattice_dim):
        for j in range(lattice_dim):
            hamiltonian[j+i*lattice_dim,j+i*lattice_dim]=2*int_strength*(np.cos(kx[j])+np.cos(ky[i]))

    return hamiltonian
     

def Green_o(w,eta,hamiltonian):
    dim=hamiltonian.shape[0]

    grn_o=complex(w,eta)*np.identity(dim,dtype=complex)-hamiltonian
    grn_o=np.linalg.inv(grn_o)

    return grn_o


h=squarehnk(30,-1)
#print(h)
a=squarehn(2,-1)
print(a)
a=np.linalg.eigvals(a)
print(a)

#'''
E=np.linspace(-5,5,500)
d=np.zeros(500)
for i in range(500):
    g=Green_o(E[i],0.01,h)
    dos=0
    for j in range(900):
        dos=dos+(g[j,j]).imag
    dos=(-1/np.pi)*dos
    d[i]=dos


plt.plot(E,d)
plt.show()
#'''
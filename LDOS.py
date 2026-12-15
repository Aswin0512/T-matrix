import numpy as np
import math as ma
import matplotlib.pyplot as plt

def squarehn(lattice_dim,int_strength):
    hdim=lattice_dim**2
    hamiltonian=np.zeros((hdim,hdim),dtype=float)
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

            hamiltonian[i1,j1]=hamiltonian[j1,i1]=int_strength
            hamiltonian[i1,j2]=hamiltonian[j2,i1]=int_strength
            hamiltonian[i1,j3]=hamiltonian[j3,i1]=int_strength
            hamiltonian[i1,j4]=hamiltonian[j4,i1]=int_strength

    return hamiltonian

def squarehnk(lattice_dim,int_strength):
    k=np.linspace(-np.pi,np.pi,lattice_dim,endpoint=False)
    kx=k
    ky=k
    hdim=lattice_dim**2
    hamiltonian=np.zeros((hdim,hdim),dtype=float)
    for i in range(lattice_dim):
        for j in range(lattice_dim):
            hamiltonian[j+i*lattice_dim,j+i*lattice_dim]=2*int_strength*(np.cos(kx[j])+np.cos(ky[i]))

    return hamiltonian
     

def Green_o(w,eta,hamiltonian):
    dim=hamiltonian.shape[0]

    grn_o=complex(w,eta)*np.identity(dim,dtype=complex)-hamiltonian
    grn_o=np.linalg.inv(grn_o)

    return grn_o

def impurity(v,lattice_dim):
    hdim=lattice_dim**2
    vmatrix=np.zeros((hdim,hdim),dtype=float)
    vi=int(hdim/2)
    vmatrix[vi,vi]=v

    return vmatrix


def Tmatrix(impurity,green_o):
    vdim=impurity.shape[0]
    sumterm=np.identity(vdim)-np.matmul(impurity,green_o)

    tmatrix=np.matmul(impurity,np.linalg.inv(sumterm))

    return tmatrix

def Green(Green_o,tmatrix):
    g=np.matmul(Green_o,tmatrix)
    g=np.matmul(g,Green_o)
    g=Green_o+g

    return g

latticedim=30
noepnts=500
ho=squarehn(latticedim,-1)
v=impurity(4,latticedim)

eta=0.25
hdim=ho.shape[0]

E=np.linspace(-6,6,noepnts)
d=np.zeros((noepnts,2),dtype=float)

ndos=0
for i in range(E.shape[0]):
    go=Green_o(E[i],eta,ho)
    t=Tmatrix(v,go)
    g=Green(go,t)
    #g=Green_o(E[i],eta,ho)
    dos=0
    for j in range(hdim):
        dos=dos+(g[j,j]).imag
    dos=(-1/np.pi)*dos
    d[i,0]=dos

d[:,0]=d[:,0]/hdim
d[:,1]=E

np.savetxt("data2_imp(4).txt",d)
    


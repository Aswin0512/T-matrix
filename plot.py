import numpy as np
import matplotlib.pyplot as plt


data=np.loadtxt("/home/aswin/Aswin/PhD/Research_and_tools/Code/data2_imp(4).txt")

plt.plot(data[:,1],data[:,0])
plt.xlabel("Energy")
plt.ylabel("density of states")
plt.title("Density of states(v=4)")
plt.show()

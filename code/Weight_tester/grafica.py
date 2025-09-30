import numpy as np
import matplotlib.pyplot as plt

x, y = np.loadtxt("code\Weight_tester\CW_test_LD_L30_m125_mu1.000000_D0.200000_theta-0.850000_beta125.000000.dat", unpack=True)



plt.scatter(x, y/1000, marker = 'o', color = 'blue', s=1)
plt.axvline(x=27108000, color='red', linestyle='-', linewidth=1)


plt.xlabel('MCS')
plt.ylabel(r'ln $\Omega$ (C) . $10^3$')
plt.title(r'Ising-FM, D = 0.20, $\theta = -0.85 \pi$')
plt.grid(True)

plt.show()
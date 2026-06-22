import numpy as np
import matplotlib.pyplot as plt

# Параметры канала
H = 64
U_max = 0.455

y_analytic = np.linspace(0, H, 64)

U_analytic = U_max * (1-((y_analytic-H/2)/(H/2))**2)

plt.plot(U_analytic, y_analytic, 'r--', linewidth=2, label='Аналитический профиль')

plt.legend()
plt.grid(True)
plt.show()
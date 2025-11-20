import numpy as np
import matplotlib.pyplot as plt

# 1. Загрузка данных из файла
data = np.loadtxt(r"C:\Users\Asus\Desktop\ghjuf\computing\project\a8n0.5k.dat")
x = data[:, 0]
y = data[:, 1]
u = data[:, 2]

# 2. Преобразуем в сетку для contour
X_unique = np.unique(x)
Y_unique = np.unique(y)
X, Y = np.meshgrid(X_unique, Y_unique)

# 3. Преобразуем u в матрицу той же формы
U = u.reshape(len(Y_unique), len(X_unique))

# 4. Построение контурного графика с цветовой шкалой
plt.figure(figsize=(8,6))
contourf = plt.contourf(Y, X, U, levels=20, cmap='viridis')
plt.xlabel("x")
plt.ylabel("y")
plt.title("Contour plot of u(x,y)")

# 5. Добавляем цветовую шкалу справа
cbar = plt.colorbar(contourf)
cbar.set_label("u(x,y)")

# 6. Отметим максимальное значение на цветовой шкале
max_u = np.max(U)
cbar.ax.text(1.05, 1.0, f'Max: {max_u:.3f}', transform=cbar.ax.transAxes, va='top')

plt.show()

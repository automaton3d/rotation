import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D

def load_state(filename):
    data = []
    with open(filename, 'r') as f:
        for line in f:
            if line.startswith('#') or line.startswith('x'):
                continue
            parts = line.strip().split()
            if len(parts) >= 3:
                x, y, z = int(parts[0]), int(parts[1]), int(parts[2])
                data.append([x, y, z])
    return np.array(data)

# Carrega os estados
before = load_state('before_rotation.dat')
after = load_state('after_rotation.dat')

# Extrai L do arquivo
with open('before_rotation.dat', 'r') as f:
    for line in f:
        if line.startswith('# L ='):
            L = int(line.split('=')[1].strip())
            break

# Visualização com voxels MENORES
fig = plt.figure(figsize=(16, 8))

# Antes
ax1 = fig.add_subplot(121, projection='3d')
ax1.scatter(before[:, 0], before[:, 1], before[:, 2], 
           c='blue', marker='s', s=2, alpha=0.8, label='Cubo')  # s=10 (era 30)

# Bordas da grade
ax1.plot([0, L, L, 0, 0], [0, 0, L, L, 0], [0, 0, 0, 0, 0], 'k--', alpha=0.3, linewidth=1)
ax1.plot([0, L, L, 0, 0], [0, 0, L, L, 0], [L, L, L, L, L], 'k--', alpha=0.3, linewidth=1)
ax1.plot([0, 0], [0, 0], [0, L], 'k--', alpha=0.3, linewidth=1)
ax1.plot([L, L], [0, 0], [0, L], 'k--', alpha=0.3, linewidth=1)
ax1.plot([0, 0], [L, L], [0, L], 'k--', alpha=0.3, linewidth=1)
ax1.plot([L, L], [L, L], [0, L], 'k--', alpha=0.3, linewidth=1)

ax1.set_title(f'Antes da Rotação (Cubo L/2 = {L//2})\nDentro da grade {L}×{L}×{L}')
ax1.set_xlabel('X')
ax1.set_ylabel('Y')
ax1.set_zlabel('Z')
ax1.set_xlim(0, L)
ax1.set_ylim(0, L)
ax1.set_zlim(0, L)
ax1.set_box_aspect([1, 1, 1])

# Depois
ax2 = fig.add_subplot(122, projection='3d')
ax2.scatter(after[:, 0], after[:, 1], after[:, 2], 
           c='red', marker='s', s=2, alpha=0.8, label='Cubo rotacionado')  # s=10 (era 30)

# Bordas da grade
ax2.plot([0, L, L, 0, 0], [0, 0, L, L, 0], [0, 0, 0, 0, 0], 'k--', alpha=0.3, linewidth=1)
ax2.plot([0, L, L, 0, 0], [0, 0, L, L, 0], [L, L, L, L, L], 'k--', alpha=0.3, linewidth=1)
ax2.plot([0, 0], [0, 0], [0, L], 'k--', alpha=0.3, linewidth=1)
ax2.plot([L, L], [0, 0], [0, L], 'k--', alpha=0.3, linewidth=1)
ax2.plot([0, 0], [L, L], [0, L], 'k--', alpha=0.3, linewidth=1)
ax2.plot([L, L], [L, L], [0, L], 'k--', alpha=0.3, linewidth=1)

ax2.set_title(f'Depois da Rotação (~35°)\n{len(after)} bits ativos')
ax2.set_xlabel('X')
ax2.set_ylabel('Y')
ax2.set_zlabel('Z')
ax2.set_xlim(0, L)
ax2.set_ylim(0, L)
ax2.set_zlim(0, L)
ax2.set_box_aspect([1, 1, 1])

plt.tight_layout()
plt.savefig('rotation_comparison.png', dpi=150, bbox_inches='tight')
plt.show()

print(f"Grade: {L}×{L}×{L}")
print(f"Cubo inicial: {L//2}×{L//2}×{L//2} = {(L//2)**3} células")
print(f"Bits antes: {len(before)}")
print(f"Bits depois: {len(after)}")
print(f"Diferença: {len(after) - len(before)} bits")
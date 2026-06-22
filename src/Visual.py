import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import RegularPolygon, FancyArrow
from matplotlib.collections import PatchCollection
import imageio
import csv

with open("config.txt") as f:
    w, h = map(int, f.read().split())
    grid_width, grid_height = w, h
r_hex       = 1.0
scale_arrow = 0.6

centers = []
for j in range(grid_height):
    for i in range(grid_width):
        x0 = r_hex * np.sqrt(3) * (i + 0.5 * (j % 2))
        y0 = r_hex * 3/2 * j
        centers.append((x0, y0))
centers = np.array(centers)

angles = {
    0: 0,             
    1: np.pi / 3,     
    2: 2 * np.pi / 3, 
    3: np.pi,         
    4: 4 * np.pi / 3, 
    5: 5 * np.pi / 3  
}
frames = []
csv_files = sorted(
    [f for f in os.listdir('frames') if f.endswith('.csv')],
    key=lambda s: int(s.split('_')[1].split('.')[0])
)

def read_wall_csv(filename):
    with open(filename, newline='') as csvfile:
        reader = csv.reader(csvfile)
        is_wall = [[cell == '1' for cell in row] for row in reader]
    return is_wall

is_wall = read_wall_csv("wall.csv")

os.makedirs('images', exist_ok=True)

for frame_index, fname in enumerate(csv_files):
    grid_data = np.loadtxt(os.path.join('frames', fname), delimiter=',', dtype=int)
    flat = grid_data.flatten()

    fig, ax = plt.subplots(figsize=(10,10))
    ax.set_aspect('equal')
    ax.axis('off')

    patches = []
    for idx, (x0, y0) in enumerate(centers):
        y = idx // grid_width
        x = idx % grid_width

        if is_wall[y][x]:
            facecolor = 'black'
        else:
            facecolor = 'white'

        hexagon = RegularPolygon((x0, y0), numVertices=6, radius=r_hex,
                                orientation=np.radians(30),
                                facecolor=facecolor, edgecolor='gray')
        patches.append(hexagon)

    ax.add_collection(PatchCollection(patches, match_original=True))

    for idx, mask in enumerate(flat):
        x0, y0 = centers[idx]
        cnt = bin(mask).count('1')
        if cnt > 0:
            for bit in range(7):
                if mask & (1 << bit):
                    if bit == 6:
                        ax.scatter(x0, y0, marker='o', s=r_hex * 50, color='blue', zorder=3)
                    else:
                        ang = angles[bit]
                        dx = scale_arrow * np.cos(ang)
                        dy = scale_arrow * np.sin(ang)
                        arrow = FancyArrow(x0, y0, dx, dy,
                                           width=0.08, length_includes_head=True,
                                           head_width=0.25, head_length=0.3,
                                           color='red' if cnt > 1 else 'blue',
                                           zorder=2)
                        ax.add_patch(arrow)

    padding = r_hex * 1.2
    ax.set_xlim(centers[:,0].min() - padding, centers[:,0].max() + padding)
    ax.set_ylim(centers[:,1].min() - padding, centers[:,1].max() + padding)

    fig.canvas.draw()
    img = np.array(fig.canvas.buffer_rgba(), copy=True)
    frames.append(img)

    img_path = os.path.join('images', f"frame_{frame_index:04d}.png")
    fig.savefig(img_path, dpi=100, bbox_inches='tight')
    plt.close(fig)

imageio.mimsave('fhp_hex_grid_directions.gif', frames, fps=10)
print("GIF сохранён как fhp_hex_grid_directions.gif")
print("Изображения кадров сохранены в папке 'images'")

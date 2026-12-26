import argparse
import csv
import matplotlib as mpl
from matplotlib.animation import FuncAnimation
import matplotlib.patches as patches
import matplotlib.pyplot as plt
import pandas as pd

parser = argparse.ArgumentParser(description="Create an MP4 from the solver temperature profiles.")
parser.add_argument("--no-show", action="store_true",
                    help="Save the video without opening a plot window.")
args = parser.parse_args()
if args.no_show:
  plt.switch_backend("Agg")

# 1. Read data 
# Preserve the t=0 label when the spatial column is also headed "0".
with open('temperature_profile.csv', newline='') as profile_file:
  profile_headers = next(csv.reader(profile_file))
df = pd.read_csv('temperature_profile.csv', header=0,
                 names=['x'] + profile_headers[1:])

x_grid = df.iloc[:, 0].values
temp_data = df.iloc[:, 1:]  # All columns after the first are time steps
time_labels = temp_data.columns  # Column headers (e.g., time values)

# Calculate global min/max 
min_temp = 0  # Or temp_data.min().min()
max_temp = temp_data.max().max()

# 2. Set up colormap and normalizer
color_num = 500
cmap = mpl.colormaps['coolwarm'].resampled(color_num)
norm = mpl.colors.Normalize(vmin=min_temp, vmax=max_temp)

# 3. Initialize the figure and create the rectangles ONCE
fig, ax = plt.subplots(figsize=(8, 3))
ax.set_ylim(x_grid.max(), x_grid.min())  # Burning surface (x = 0) at the top
ax.set_xlim(0, 1)
ax.set_xticks([])  # Hide x-axis ticks since width is arbitrary
ax.set_ylabel('Position (x_grid)')

# Calculate the vertical height of each grid cell
heights = [x_grid[i + 1] - x_grid[i] for i in range(len(x_grid) - 1)]
heights.append(heights[-1])  # Repeat last height for the final point

rects = []
initial_temps = temp_data.iloc[:, 0].values
for y, h, val in zip(x_grid, heights, initial_temps):
  color = cmap(norm(val))
  rect = patches.Rectangle(
      (0, y), 1, h, facecolor=color, edgecolor=color, linewidth=0.5
  )
  ax.add_patch(rect)
  rects.append(rect)

# Add colorbar and dynamic title
sm = mpl.cm.ScalarMappable(cmap=cmap, norm=norm)
sm.set_array([])
plt.colorbar(sm, ax=ax, label='Temperature')
title = ax.set_title(f'Time: {time_labels[0]}')


# 4. Update function for each frame (column)
def update(frame_idx):
  current_temps = temp_data.iloc[:, frame_idx].values
  for rect, val in zip(rects, current_temps):
    color = cmap(norm(val))
    rect.set_facecolor(color)
    rect.set_edgecolor(color)

  title.set_text(f'Time: {time_labels[frame_idx]}')
  return rects + [title]


# 5. Build and save the animation
fps = 30
anim = FuncAnimation(
    fig,
    update,
    frames=temp_data.shape[1],  # Number of time columns
    interval=1000 / fps,  # Delay between frames in milliseconds
    blit=True,
)

# save vid
anim.save('temperature_evolution.mp4', writer='ffmpeg', fps=fps, dpi=200)
print('Saved video: temperature_evolution.mp4')

# Save as gif
#anim.save('temperature_evolution.gif', writer='pillow', fps=fps)

if not args.no_show:
  plt.show()
plt.close(fig)

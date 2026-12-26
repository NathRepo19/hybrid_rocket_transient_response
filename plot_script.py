import argparse
import pandas as pd 
import matplotlib.pyplot as plt
import math
import csv

parser = argparse.ArgumentParser(description="Plot solver profiles and regression history.")
parser.add_argument("--no-show", action="store_true",
                    help="Save the figure without opening a plot window.")
args = parser.parse_args()
if args.no_show:
    plt.switch_backend("Agg")
## Define constants
steady_surf_temp = 620
far_bc_temp = 300 
del_T = steady_surf_temp - far_bc_temp



with open('temperature_profile.csv', newline='') as profile_file:
    profile_headers = next(csv.reader(profile_file))
df = pd.read_csv('temperature_profile.csv', header=0,
                 names=['x'] + profile_headers[1:])
df_2 = pd.read_csv('regression_time_history.csv')

fig, (ax1, ax2,ax3) = plt.subplots(nrows=1, ncols=3, figsize=(18, 5))


x_grid = df.iloc[:,0]
t = df_2.iloc[:,0]
r_dot = df_2.iloc[:,1]

diff_series = abs(df.iloc[:,1] - df.iloc[:,-1])
threshold = 10**(-3)
diff_series = [i for i in diff_series if i>threshold]
l = len(diff_series)
x_cutoff = x_grid[l]
x_cutoff = math.ceil(x_cutoff)
label_every = 25  # Label 0.0, 0.5, 1.0, ...; still plot every time column.
label_colors = plt.get_cmap("tab10")


time_list = [float(col) for col in df.columns[1:]]

for index, col in enumerate(df.columns[2:]):
        
    # time_array.append(col)
    # print(time_array)

    selected = index % label_every == 0 
    ax1.plot(
        x_grid,
        df[col],
        label=f"{float(col):.2f}" if selected else "_nolegend_",
        color=label_colors((index // label_every) % 25) if selected else "0.8",
        linewidth=1.8 if selected else 1.0,
        # Keep selected curves visible, especially the overlapping initial curve.
        zorder=4 if index == 0 else (3 if selected else 2),
    )

ax1.set_xlim(0,x_cutoff)
ax1.set_xlabel("X Co-ordinate")
ax1.set_ylabel("Non-dimensional temperature")
# ax1.legend(title="Non-dimensional time")
# ax1.legend(False)


surface_row = x_grid.eq(0)
surf_temp_history = df.loc[surface_row].iloc[0, 1:]
surf_temp_history = del_T * surf_temp_history + far_bc_temp
ax3.plot(time_list,surf_temp_history,linewidth = 1.8,color = 'k',linestyle = '--') 
ax3.set_xlabel("Non-dimensional time")
ax3.set_ylabel("Surface temperature (K)")



ax2.plot(t,r_dot,linewidth = 1.8,linestyle = '-',color = 'k')
ax2.set_xlabel("Non-Dimensional Time")
ax2.set_ylabel("Non-Dimensional Regression Rate")
ax2.set_xlim(0,max(t))



plt.tight_layout()
fig.savefig("solver_plots.png", dpi=200)
print("Saved plot: solver_plots.png")
if not args.no_show:
    plt.show()
plt.close(fig)

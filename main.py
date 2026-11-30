import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
from matplotlib.colors import to_rgba
import latticemodel as lm
from pathlib import Path

GG=-1 #gag-gag
GP=-1 #gag-pol
PP=-1 #pol-pol
G0 = 0.5 #gag edge penalty
P0 = 0.5 #pol edge penalty
tau=500
n_timesteps = 100
T=1
L=50
p = [0.5,0.1,0.4]
V = np.array([[GG,GP,G0],[GP,PP,P0],[G0,P0,0]])

# # random start
# indices = np.random.default_rng().choice(3, size=(L,L), p=p)
# x = np.eye(3, dtype=int)[indices]

# ordered start
n_sites = L * L
n0 = int(0.50 * n_sites)
n1 = int(0.10 * n_sites)
n2 = n_sites - n0 - n1

states = np.array(
    [[1, 0, 0]] * n0 +
    [[0, 1, 0]] * n1 +
    [[0, 0, 1]] * n2
)

x = states.reshape(L, L, 3)

animationgrid = lm.makehoneycombgrid(L)

FACE_COLORS = np.array([
    to_rgba("tab:blue", alpha=1.0),
    to_rgba("tab:orange", alpha=1.0),
    to_rgba("grey", alpha=0.0),
])
EDGE_COLORS = np.array([
    to_rgba("tab:blue", alpha=1.0),
    to_rgba("tab:orange", alpha=1.0),
    to_rgba("grey", alpha=0.0),
])

flat_coords = animationgrid.reshape(-1, 2)
flat_states, energies = lm.simulate(L, T, x, V, n_timesteps)

indices = np.arange(len(energies))
plt.plot(indices, energies, marker=".")
plt.xlabel("timestep")
plt.ylabel("Energy")
plt.tight_layout()

output = Path.cwd() / "plot.png"
plt.savefig(output, dpi=300, bbox_inches="tight")

fig, ax = plt.subplots()
scat = ax.scatter(
    flat_coords[:,0], flat_coords[:,1],
    facecolors=FACE_COLORS[flat_states[:,0]],
    edgecolors=EDGE_COLORS[flat_states[:,0]],
    s=10,
    linewidths=1.5
)

def update(frame):
    scat.set_facecolors(FACE_COLORS[flat_states[:,frame]])
    scat.set_edgecolors(EDGE_COLORS[flat_states[:,frame]])
    return scat,

ani = FuncAnimation(
    fig,
    update,
    frames=range(flat_states.shape[1]),
    interval=tau,
    blit=True
)
plt.show()


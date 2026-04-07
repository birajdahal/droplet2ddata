import matplotlib.animation as animation
from matplotlib import colors
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

interval_pause = 100
repeat_pause = 1000

file = "film.dat"

fig = plt.figure()

# number of grid points in x, y directions
N=100
M=100

Lx = 5.0
Ly = 5.0
dtnext = 1.0

data = pd.read_csv(file, sep=" ", header=None)
steps = int(len(data)/(M*N))

init_state = np.array(data.loc[0:M*N-1,2]).reshape(M, N)


fig = plt.figure()
ax = plt.gca()


leg = ax.legend([plt.Rectangle((1,1),1,1)],["time0"], loc='lower right',prop={'size':12})

img = ax.imshow(init_state,vmin=0.1, vmax=0.3, animated=True)

fig.colorbar(img)

def update(step):
    state = np.array(data.loc[step*M*N:step*M*N+M*N-1,2]).reshape(M, N)
    img.set_data(state)
    lab = 'time = '+str(dtnext*step)
    leg.texts[0].set_text(lab)

ani = animation.FuncAnimation(fig,update,frames = steps, 
                              interval=interval_pause,repeat_delay=repeat_pause)
ani.save("2D_thinFilm.mp4")

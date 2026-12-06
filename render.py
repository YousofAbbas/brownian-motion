"""Render the sampled C++ paths and ensemble moments, offline."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np
from PIL import Image

FIG = Path("figures")
HURST = (0.2, 0.5, 0.8)
INK = ("#643489", "#202020", "#216a79")


def load(name):
    return np.loadtxt(Path("output") / name, delimiter=",", skiprows=1).T


def animate(fig, indices, update, filename):
    frames = []
    for index in indices:
        update(index)
        fig.canvas.draw()
        frames.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3].copy()))
    frames[0].save(FIG / filename, save_all=True, append_images=frames[1:],
                   duration=[90]*(len(frames)-1)+[800], loop=0, disposal=2)


def spatial():
    t, x, y, z = load("trajectory.csv")
    # Orthographic view: +x goes right, +y left, and +z vertically up.
    azimuth, elevation = np.radians([54, 21])
    right = [np.sin(azimuth), -np.cos(azimuth), 0]
    up = [np.sin(elevation)*np.cos(azimuth), np.sin(elevation)*np.sin(azimuth),
          np.cos(elevation)]
    camera = np.array([right, up]).T
    data = np.column_stack((x, y, z))
    lo, hi = data.min(axis=0), data.max(axis=0)
    margin = .025*(hi-lo)
    lo, hi = lo-margin, hi+margin
    points = data @ camera
    fig, ax = plt.subplots(figsize=(7.2, 5.4), dpi=115)
    fig.subplots_adjust(left=.005, right=.995, bottom=.005, top=.995)
    ax.set_aspect('equal')
    ax.set_axis_off()
    bounds = [points]
    span = max(np.ptp(points, axis=0))
    for dim, label in enumerate(('x','y','z')):
        base = lo.copy()
        if dim == 2:
            base[1] = hi[1]
        end = base.copy()
        end[dim] = hi[dim]
        line = np.stack((base, end)) @ camera
        ax.plot(*line.T, color='#888888', lw=.65)
        offset = np.array([-.018,0] if dim==2 else [0,-.023])*span
        bounds.append(line)
        for tick in MaxNLocator(4).tick_values(lo[dim],hi[dim]):
            if lo[dim] <= tick <= hi[dim]:
                pos = base.copy()
                pos[dim] = tick
                pt = pos @ camera
                at = pt + offset
                ax.plot(*np.stack((pt, pt+.32*offset)).T,color='.55',lw=.6)
                ax.text(*at,f'{tick:g}',ha='right' if dim==2 else 'center',
                        va='center' if dim==2 else 'top',fontsize=9)
        at = line.mean(axis=0) + offset*(4.2 if dim==2 else 3.8)
        ax.text(*at,f'${label}$',fontsize=18,ha='center',va='center')
        bounds.append(at[None,:])
    bounds = np.vstack(bounds)
    ax.set_xlim(bounds[:,0].min()-.035*span,bounds[:,0].max()+.03*span)
    ax.set_ylim(bounds[:,1].min()-.047*span,bounds[:,1].max()+.025*span)
    # Match the canvas to these limits so equal aspect does not add letterboxing.
    width, height = np.ptp(ax.get_xlim()), np.ptp(ax.get_ylim())
    fig.set_size_inches(7.2, 7.2*height/width)
    trace, = ax.plot([],[],color='#121212',lw=.37)
    style = dict(marker='o',ms=7,ls='none',mfc='none',mec='#2044ba',mew=1.1)
    ax.plot(*points[0],**style)
    tip, = ax.plot([],[],**style)
    def update(i):
        trace.set_data(*points[:i+1].T)
        tip.set_data(*points[i:i+1].T)

    update(len(t)-1)
    fig.savefig(FIG/"trajectory-3d.png",dpi=225)
    animate(fig,np.linspace(0,len(t)-1,49,dtype=int),update,"trajectory-3d-reframed.gif")
    plt.close(fig)


def roughness():
    t,*paths=load("fractional.csv")
    fig,axes=plt.subplots(1,3,figsize=(9,3.5),sharey=True,dpi=95)
    fig.subplots_adjust(left=.09,right=.98,bottom=.2,top=.84,wspace=.13)
    lo,hi=np.min(paths),np.max(paths)
    lines=[]
    for ax,h,col in zip(axes,HURST,INK):
        ax.set(xlim=(0,1),ylim=(lo-.1,hi+.1),xlabel="$t$",title=f"$H={h}$")
        ax.spines[["top","right"]].set_visible(False)
        ax.axhline(0,color=".78",lw=.55)
        lines.append(ax.plot([],[],color=col,lw=1.05)[0])
    axes[0].set_ylabel("$B_H(t)$")
    def update(i):
        for line,p in zip(lines,paths):
            line.set_data(t[:i+1],p[:i+1])
    animate(fig,np.linspace(0,len(t)-1,49,dtype=int),update,"hurst-comparison.gif")
    plt.close(fig)


def scaling():
    t,*means=load("moments.csv")
    fig,ax=plt.subplots(figsize=(6.6,4))
    for h,m,col in zip(HURST,means,INK):
        ax.loglog(t[1:],t[1:]**(2*h),color=col,lw=1)
        idx=np.unique(np.geomspace(1,len(t)-1,22).astype(int))
        ax.scatter(t[idx],m[idx],s=17,facecolor="white",edgecolor=col,label=f"$H={h}$")
        print(f"H={h}: fitted exponent {np.polyfit(np.log(t[8:]),np.log(m[8:]),1)[0]:.3f}")
    ax.spines[["top","right"]].set_visible(False)
    ax.set(xlabel="Time $t$",ylabel=r"Mean square displacement $\langle B_H(t)^2\rangle$")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(FIG/"scaling.png",dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    FIG.mkdir(exist_ok=True)
    spatial()
    roughness()
    scaling()

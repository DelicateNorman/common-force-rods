"""Create the illustrations of finite-bin costs and the scaled profile."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from moments import cost
from profile import by_convolution
def style(ax,label):
    for sp in ax.spines.values():sp.set_visible(False)
    ax.tick_params(axis='both',labelsize=8,length=0,pad=3,colors='#314b60')
    ax.grid(axis='y',linewidth=.4,color='#d8e2e8')
    ax.set_axisbelow(True)
    ax.set_title(label,color='#102c40',loc='left',fontsize=9,pad=5)
    ax.margins(x=0)
def save(fig,file):
    fig.savefig(file,metadata={'CreationDate':None,'ModDate':None})
p,q=55,89
k=np.arange(2*q+1)
costs=np.array([cost(p,q,r)/q for r in k])
fig,axs=plt.subplots(1,2,figsize=(6.1,1.75))
fig.subplots_adjust(left=.08,right=.97,bottom=.17,top=.79,wspace=.37)
for ax,label in zip(axs,['Normalized cost','Slope between successive bins']):
    style(ax,label)
    ax.axvline(1,c='#b04e2c',lw=.8,ls='--')
    ax.set_xticks([0,.5,1,1.5,2])
axs[0].plot(k/q,costs,c='#056457',lw=1.6)
axs[1].stairs(np.diff(costs)*q,k/q,baseline=None,color='#056457',lw=1.3)
save(fig,'cost.pdf')
x,y=by_convolution()
fig,axs=plt.subplots(1,2,figsize=(6.25,2.05))
fig.subplots_adjust(left=.05,right=.97,bottom=.14,top=.84,wspace=.36)
for ax,label in zip(axs,['Scaled jump profile H','Outside the central interval']):
    style(ax,label)
    ax.axhline(0,color='#647888',lw=.55)
for i,r in enumerate([(-.7,0),(0,1),(1,1.7)]):
    take=(x>=r[0])&(x<=r[1])
    axs[0].plot(x[take],y[take]+2*(i==1),c='#056457',lw=1.4)
axs[0].set_xticks([-.5,0,.5,1,1.5])
take=(x>=1.5)&(x<=2.6)
axs[1].plot(x[take],y[take],c='#056457',lw=1.4)
axs[1].fill_between(x[take],y[take],0,where=y[take]<0,alpha=.25,color='#b04e2c')
axs[1].set_xticks([1.5,1.75,2,2.25,2.5])
save(fig,'profile.pdf')

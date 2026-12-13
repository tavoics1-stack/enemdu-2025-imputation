"""Regenera las figuras de desempeño y sesgo desde sus agregados."""

import argparse
from pathlib import Path

from verificar_figuras import datos_figuras
from verificar_principales import CONDICIONES


def generar_figuras(raiz, salida):
    import matplotlib
    import numpy as np

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import TwoSlopeNorm
    from matplotlib.ticker import MultipleLocator

    pfc, rmse, cca, sesgos = datos_figuras(raiz)
    pfc, rmse, cca = map(np.asarray, (pfc, rmse, cca))
    conds = CONDICIONES
    salida.mkdir()
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.labelsize':9,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':9,'savefig.facecolor':'white'})
    fig,ax=plt.subplots(2,3,figsize=(7.25,4.25),sharey='row',sharex=True)
    for row,(data,lab,ylim,step) in enumerate([(pfc,'PFC (%)',(35,55),5),(rmse,'RMSE (pp)',(0,4),1)]):
        for j,mech in enumerate(['MCAR','MAR','MNAR']):
            a=ax[row,j]; x=[10,20,30]; sl=slice(j*3,j*3+3)
            a.plot(x,data[sl,0],color='#174a73',marker='o',ms=4,lw=1.7,label='MICE-polr')
            a.plot(x,data[sl,1],color='#ac461e',marker='s',ms=4,lw=1.7,ls='--',label='missForest')
            if row==1: a.plot(x,cca[sl],color='#414141',marker='^',ms=4,lw=1.6,ls=':',label='CCA')
            a.set_ylim(*ylim); a.set_xticks(x); a.yaxis.set_major_locator(MultipleLocator(step)); a.grid(axis='y',alpha=.22); a.set_axisbelow(True)
            if row==0: a.set_title(mech,fontweight='bold',pad=6)
            if j==0: a.set_ylabel(('A. ' if row==0 else 'B. ')+lab)
            if row==1: a.set_xlabel('Ausencia objetivo (%)')
    fig.legend(*ax[1,0].get_legend_handles_labels(),loc='upper center',ncol=3,frameon=False,bbox_to_anchor=(.5,.99))
    fig.subplots_adjust(top=.86,bottom=.14,left=.105,right=.985,hspace=.32,wspace=.22)
    fig.savefig(salida/'figura1_desempeno.png',dpi=600); plt.close(fig)
    methods=['MICE-polr','missForest']
    fig,axs=plt.subplots(2,1,figsize=(7.25,5.1)); lim=6; norm=TwoSlopeNorm(vmin=-lim,vcenter=0,vmax=lim)
    for a,m,bloque in zip(axs, methods, sesgos, strict=True):
        z=np.asarray(bloque); im=a.imshow(z,cmap='RdBu_r',norm=norm,aspect='auto',interpolation='nearest')
        for i in range(6):
            for j in range(9):
                v=z[i,j]; a.text(j,i,f'{v:+.2f}',ha='center',va='center',fontsize=7.6,color='white' if abs(v)>3.4 else '#17202a')
        a.set_yticks(range(6),['H ≤20','H 21–39','H ≥40','M ≤20','M 21–39','M ≥40']); a.set_xticks(range(9),[c[-2:] for c in conds]); a.tick_params(length=0); a.set_title(m,loc='left',fontsize=10,fontweight='bold',pad=12)
        for j in [2.5,5.5]: a.axvline(j,color='white',lw=2)
        a.axhline(2.5,color='white',lw=2)
        for j,mech in enumerate(['MCAR','MAR','MNAR']): a.text(1+3*j,-.85,mech,ha='center',va='bottom',fontsize=8.5,fontweight='bold')
        a.set_xlim(-.5,8.5); a.set_ylim(5.5,-1.05)
        for spine in a.spines.values(): spine.set_visible(False)
    fig.subplots_adjust(left=.115,right=.89,top=.90,bottom=.09,hspace=.50)
    cax=fig.add_axes([.92,.17,.018,.64]); cb=fig.colorbar(im,cax=cax,ticks=[-6,-3,0,3,6]); cb.set_label('Sesgo (pp)',fontsize=9); cb.ax.tick_params(labelsize=8)
    fig.text(.50,.018,'Ausencia objetivo (%); H: hombres, M: mujeres',ha='center',fontsize=8.5)
    fig.savefig(salida/'figura2_sesgos.png',dpi=600); plt.close(fig)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("salida", type=Path, help="Directorio nuevo para el PNG de cada figura")
    args = parser.parse_args()
    raiz = Path(__file__).resolve().parents[1]
    destino = args.salida.resolve()
    if destino.is_relative_to(raiz) or destino.exists() or not destino.parent.is_dir():
        parser.error("La salida debe ser una carpeta nueva fuera del repositorio")
    generar_figuras(raiz, destino)

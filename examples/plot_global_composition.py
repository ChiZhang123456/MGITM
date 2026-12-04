"""O₂⁺ maps and day/night altitude profiles from the matched global Julia and Fortran runs."""
import argparse
from pathlib import Path
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"validation"))
from compare_column import NEUTRAL, IONS, write_rows
from compare_global import GLOBAL_FIELDS

LABELS = {"CO2":r"$\mathrm{CO}_2$", "N2":r"$\mathrm{N}_2$", "O2":r"$\mathrm{O}_2$",
          "N(4S)":r"$\mathrm{N}(^4\mathrm{S})$", "N(2D)":r"$\mathrm{N}(^2\mathrm{D})$",
          "O+":r"$\mathrm{O}^+$", "O2+":r"$\mathrm{O}_2^+$", "CO2+":r"$\mathrm{CO}_2^+$",
          "N2+":r"$\mathrm{N}_2^+$", "NO+":r"$\mathrm{NO}^+$", "CO+":r"$\mathrm{CO}^+$",
          "C+":r"$\mathrm{C}^+$", "e-":"Electrons"}
DAY, NIGHT = "#a54318", "#1c5483"


def edges(centers):
    mid=(centers[1:]+centers[:-1])/2
    return np.r_[2*centers[0]-mid[0],mid,2*centers[-1]-mid[-1]]


def spatial_weights(state):
    lon=np.rad2deg(state[0,0,:,0])
    lat=np.rad2deg(state[0,:,0,1])
    ex,ey=edges(lon),edges(lat)
    area=np.diff(np.sin(np.deg2rad(ey)))[:,None]*np.diff(np.deg2rad(ex))[None,:]
    np.testing.assert_allclose(area.sum(),4*np.pi,atol=1e-13,rtol=0)
    return lon,lat,area


def mean_profile(field, weights):
    if weights.sum()<=0:
        raise ValueError("Region has zero area")
    return np.einsum("zyx,yx->z",field,weights)/weights.sum()


def ion_maps(a,b,z,lon,lat,area,stamp,out,results):
    n=GLOBAL_FIELDS.index("O2+")
    k=mean_profile(a[...,n],area).argmax()
    f,j=a[k,...,n]*1e-6,b[k,...,n]*1e-6
    if (f<=0).any():
        raise ValueError("Relative O2+ differences require positive reference density")
    relative=(j-f)/f
    max_error=np.max(np.abs(relative))
    factor,unit=(1e9,"ppb") if max_error<1e-7 else (1e6,"ppm")
    extent=max(max_error*factor,1e-12)
    scale=Normalize(min(j.min(),f.min())/1e5,max(j.max(),f.max())/1e5)
    fig,axes=plt.subplots(1,3,figsize=(14,4.7))
    fig.subplots_adjust(left=0.052,right=0.987,top=0.83,bottom=0.30,wspace=0.17)
    images=[]
    for ax,value,cmap,norm,title in zip(axes,[f/1e5,j/1e5,relative*factor],
            ["viridis","viridis","RdBu_r"],[scale,scale,Normalize(-extent,extent)],
            ["Original Fortran","Julia on Windows","Julia relative to Fortran"],strict=True):
        images.append(ax.pcolormesh(edges(lon),edges(lat),value,cmap=cmap,norm=norm,shading="flat"))
        ax.set(xlim=(0,360),ylim=(-90,90),xticks=np.arange(0,361,90),yticks=np.arange(-90,91,45),
               xlabel="East longitude (°)",aspect="equal")
        ax.set_title(title,loc="left",fontsize=12)
    axes[0].set_ylabel("Latitude (°)")
    sza=a[k,...,GLOBAL_FIELDS.index("sza_deg")]
    write_rows(results/"o2plus_map.tsv",[
        dict(utc=stamp+"Z",alt_km=z[k],lon_deg_e=lon[x],lat_deg_n=lat[y],sza_deg=sza[y,x],
             fortran_cm3=f[y,x],julia_cm3=j[y,x],relative_difference=relative[y,x])
        for y,x in np.ndindex(f.shape)])
    for ax in axes[:2]:
        ax.contour(np.r_[lon[-1]-360,lon,lon[0]+360],lat,np.c_[sza[:,-1],sza,sza[:,0]],
                   levels=[90],colors="white",linewidths=1.1)
    axes[0].legend([Line2D([],[],color="white",lw=1.2)],["Terminator"],loc="lower left",fontsize=8,
                   facecolor="#192936",edgecolor="none",framealpha=0.8,labelcolor="white")
    boxes=[ax.get_position() for ax in axes]
    for im,x0,x1,label in [(images[0],boxes[0].x0,boxes[1].x1,r"$\mathrm{O}_2^+$ number density ($10^5$ cm$^{-3}$)"),
                            (images[2],boxes[2].x0,boxes[2].x1,f"(Julia − Fortran) / Fortran ({unit})")]:
        cb=fig.colorbar(im,cax=fig.add_axes([x0,0.15,x1-x0,0.031]),orientation="horizontal")
        cb.locator=MaxNLocator(5)
        cb.update_ticks()
        cb.set_label(label)
    fig.suptitle(f"{LABELS['O2+']} at {z[k]:.2f} km     ·     {stamp} UTC",fontsize=16,y=.97)
    fig.savefig(out/"global_o2plus_map.png",dpi=180)
    plt.close(fig)
    return k


def profile_figure(names,title,profiles,z,stamp,path):
    rows=(len(names)+3)//4
    fig,axgrid=plt.subplots(rows,4,figsize=(13,2.8*rows+1.4),sharey=True)
    fig.subplots_adjust(left=.065,right=.99,top=1-.92/fig.get_figheight(),
                        bottom=.68/fig.get_figheight(),hspace=.38,wspace=.22)
    for num,(ax,name) in enumerate(zip(axgrid.flat,names,strict=True)):
        ax.set_xscale("log")
        for region,color in [("day",DAY),("night",NIGHT)]:
            f,j=profiles[name,region]
            ax.plot(f,z,color=color,lw=1.45)
            ax.plot(j[::7],z[::7],ls="none",marker="o",mfc="none",mec=color,ms=3.8)
        ax.set_title(LABELS.get(name,name),loc="left",fontsize=11,fontweight="bold")
        ax.set_ylim(0,300)
        ax.set_yticks([0,75,150,225,300])
        ax.grid(axis="y",linewidth=.5,color="#dfe5e8")
        ax.tick_params(labelsize=9)
        # Tick densities in units of whole decades, also for near-constant species.
        all_values=np.concatenate([np.ravel(profiles[name,r]) for r in ("day","night")])
        lo,hi=np.log10([all_values.min(),all_values.max()])
        if hi-lo<.5:
            ax.set_xlim(10**(lo-.45),10**(hi+.45))
            center = 10**round((hi+lo)/2)
            ax.set_xticks([center/2, center, center*2])
            ax.set_xticklabels([f"{v:.1g}" for v in (center/2,center,center*2)])
            ax.minorticks_off()
        else:
            ax.set_xlim(10**(lo-.055*(hi-lo)),10**(hi+.055*(hi-lo)))
        if num%4==0:
            ax.set_ylabel("Altitude (km)")
    handles=[Line2D([],[],color=c,lw=2,label=r) for r,c in (("Dayside",DAY),("Nightside",NIGHT))]
    handles += [Line2D([],[],color="#30373b",lw=1.4,label="Fortran"),
                Line2D([],[],color="#30373b",ls="none",marker="o",mfc="none",label="Julia")]
    fig.suptitle(f"{title}    ·    {stamp} UTC",fontsize=16,y=.985)
    fig.legend(handles=handles,loc="upper center",bbox_to_anchor=(.5,1-.31/fig.get_figheight()),
               ncols=4,frameon=False,fontsize=10)
    fig.supxlabel(r"Area-weighted number density (cm$^{-3}$)",fontsize=11,y=.025)
    fig.savefig(path,dpi=165)
    plt.close(fig)


def fraction_figure(profiles,z,stamp,path):
    """Compare species on a common scale. Average densities over area before taking ratios."""
    fig,axes=plt.subplots(1,2,figsize=(10.4,5.7),sharey=True)
    fig.subplots_adjust(left=.078,right=.98,bottom=.26,top=.83,wspace=.13)
    for ax,group,selected,title in [
            (axes[0],IONS[:-1],["O2+","O+","NO+","CO2+"],"Positive ions"),
            (axes[1],NEUTRAL,["CO2","O","N2","Ar"],"Neutral species")]:
        values=np.stack([profiles[n,"global"][1] for n in group])
        fractions=100*values/values.sum(axis=0)
        visible=np.stack([fractions[group.index(n)] for n in selected])
        other=fractions[[i for i,n in enumerate(group) if n not in selected]].sum(axis=0)
        shares=np.vstack((visible,other))
        np.testing.assert_allclose(shares.sum(axis=0),100,atol=1e-10,rtol=0)
        colors=["#28658d","#df9254","#668e70","#ad80a1","#d6d7d4"]
        left=np.zeros_like(z)
        for s,color in zip(shares,colors,strict=True):
            ax.fill_betweenx(z,left,left+s,color=color,linewidth=0)
            left=left+s
        ax.set(xlim=(0,100),ylim=(0,300),xticks=[0,25,50,75,100],xlabel="Fraction by number (%)")
        ax.set_title(title,loc="left",fontsize=12)
        legend=[Patch(facecolor=c,label=LABELS.get(n,n)) for c,n in zip(colors,selected+["Other"],strict=True)]
        ax.legend(handles=legend,loc="upper center",bbox_to_anchor=(.5,-.19),frameon=False,
                  ncols=3,fontsize=10,columnspacing=1.2,handlelength=1.3)
    axes[0].set_ylabel("Altitude (km)")
    fig.suptitle(f"Julia global mean composition    ·    {stamp} UTC",fontsize=15,y=.96)
    fig.savefig(path,dpi=165)
    plt.close(fig)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results",type=Path,default=ROOT/"validation/global_results")
    p.add_argument("--reference",type=Path,default=ROOT/"reference/global/state.npz")
    p.add_argument("--figures",type=Path,default=ROOT/"examples/figures")
    args=p.parse_args()
    mpl.rcParams.update({"font.family":"Arial","font.size":10,"axes.spines.top":False,
                         "axes.spines.right":False,"mathtext.fontset":"dejavusans"})
    with np.load(args.reference,allow_pickle=False) as ref, np.load(args.results/"state_julia.npz",allow_pickle=False) as native:
        np.testing.assert_array_equal(ref["utc"],native["utc"])
        np.testing.assert_array_equal(native["field_ids"],GLOBAL_FIELDS)
        a,b=ref["state"][-1],native["state"][-1]
        stamp=str(ref["utc"][-1]).removesuffix("Z").replace("T"," ")
    args.figures.mkdir(parents=True,exist_ok=True)
    z=a[:,0,0,2]/1000
    lon,lat,area=spatial_weights(a)
    k=ion_maps(a,b,z,lon,lat,area,stamp,args.figures,args.results)
    day=a[0,:,:,GLOBAL_FIELDS.index("sza_deg")] < 90
    profiles,records={},[]
    for name in NEUTRAL+IONS:
        n=GLOBAL_FIELDS.index(name)
        for region,mask in [("global",np.ones_like(day)),("day",day),("night",~day)]:
            weights=area*mask
            f,j=(mean_profile(field[...,n],weights)/1e6 for field in (a,b))
            if np.any(f<=0) or np.any(j<=0):
                raise ValueError(f"Nonpositive {name} profile in {region}")
            profiles[name,region]=f,j
            for h,x,y in zip(z,f,j,strict=True):
                records.append(dict(utc=stamp+"Z",species=name,region=region,alt_km=h,
                               fortran_cm3=x,julia_cm3=y,relative_difference=(y-x)/x))
    write_rows(args.results/"composition_profiles.tsv",records)
    profile_figure(IONS,"Mars ions and electrons",profiles,z,stamp,args.figures/"global_ion_profiles.png")
    profile_figure(NEUTRAL,"Mars neutral species",profiles,z,stamp,args.figures/"global_neutral_profiles.png")
    fraction_figure(profiles,z,stamp,args.figures/"global_species_fractions.png")
    print(f"O2+ map at {z[k]:.2f} km; {len(records)} species/region/height comparisons written")


if __name__=="__main__":
    main()

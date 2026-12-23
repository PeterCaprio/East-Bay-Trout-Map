# Title, table, key, habitat legend, scale and sources. Runs inside 07_map.py.
t1,t2='The current Range of Rainbow Trout','in Contra Costa and Alameda Counties, California'
bg.text(12,34.42,t1,fontproperties=CINB,fontsize=50,color=INK,ha='center',va='center')
bg.text(12,33.42,t2,fontproperties=CINB,fontsize=41,color=INK,ha='center',va='center')
hd=lambda x,y,s:(bg.text(x,y,s,fontproperties=CINB,fontsize=20,color=INK,va='baseline'))
rule=lambda a,b,y,lw=.6,al=.6:bg.plot([a,b],[y,y],color=INK2,lw=lw,alpha=al)
REG=fp('cor',500);BOLD=fp('cor',700)
# watershed table ---------------------------------------------------------------------------------
YT=MY-.66;xl,xr=1.0,8.1;y=YT;hd(xl,y,'Watersheds')
cx=(5.15,6.62,xr)
for x,a_,b_ in zip(cx,('Trout stream','Drainage','Rainfall'),('miles in the two counties','sq mi','in / year')):
    bg.text(x,y+.19,a_,fontproperties=BOLD,fontsize=12.5,color=INK2,ha='right',va='baseline');bg.text(x,y-.03,b_,fontproperties=ITM,fontsize=12.5,color=INK2,ha='right',va='baseline')
y-=.17;rule(xl,xr,y,1,.8)
MAIN={'Walnut Creek':['Pine Creek','Bollinger Canyon Creek'],'Alameda Creek':['Arroyo Mocho']}      # side creeks listed under their own status
q=rc[rc.status.isin(['present','reported'])];present=q[q.status=='present'].groupby('watershed').miles_in_counties.sum()
side=[c for v in MAIN.values() for c in v];rep=q[(q.status=='reported')&~q.creek.isin(side)].groupby('watershed').miles_in_counties.sum()
W_=ws.set_index('name');un_=rc[rc.status=='unmeasured']
G_=[('Trout present',[(n,f'{m:.1f}',None) for n,m in present.sort_values(ascending=False).items()]),
 ('Trout reported, not recently confirmed',sorted([(n,f'{m:.1f}',None) for n,m in rep.items()]+[(r.creek,f'{r.miles_in_counties:.1f}',r.watershed) for r in q[q.creek.isin(side)&(q.status=='reported')].itertuples()],key=lambda t:-float(t[1]))),
 ('Trout recorded, length not surveyed',[(r.creek,'N/A',None if r.creek==r.watershed else r.watershed) for r in un_.itertuples()])]
done={n if w is None else None for _,v in G_ for n,_,w in v}
G_.append(('Historic range only',[(n,'\u2013',None) for n in ws.sort_values('sqmi',ascending=False).name if n not in done]))
ROW=.368
for ti,rows_ in G_:
    y-=.40;bg.text(xl,y,ti,fontproperties=ITA,fontsize=15,color=INK2 if ti[0]=='H' else TROUT_D,va='baseline')
    for n,m,par in rows_:
        y-=ROW;c=[int(WS_COL[par or n][i:i+2],16)/255 for i in(1,3,5)]
        bg.add_patch(Rectangle((xl+.03,y-.02),.28,.18,fc=c,alpha=.55,ec=c,lw=.8))
        bg.text(xl+.45,y,n,fontproperties=SEMI,fontsize=15,color=INK,va='baseline');bg.text(cx[0],y,m,fontproperties=SEMI,fontsize=15,color=INK,ha='right',va='baseline')
        if par: bg.text(xr,y,par+' watershed',fontproperties=ITM,fontsize=13.5,color=INK2,ha='right',va='baseline');print(n,m,par)
        else:
            v=W_.loc[n];print(n,m,round(v.sqmi,1),round(v.rain_in))
            for x,t in zip(cx[1:],(f'{v.sqmi:,.0f}' if v.sqmi>=10 else f'{v.sqmi:.1f}',f'{v.rain_in:.0f}')): bg.text(x,y,t,fontproperties=SEMI,fontsize=15,color=INK,ha='right',va='baseline')
    y-=.11;rule(xl,xr,y,.5,.35)
print('table bottom',round(y,2))
# key ---------------------------------------------------------------------------------------------
kx=9.0;y=YT;hd(kx,y,'Map key');y-=.17;rule(kx,13.35,y,1,.8);kt=lambda s:bg.text(kx+1.05,y,s,fontproperties=SEMI,fontsize=15,color=INK,va='center')
wav=lambda y:(np.linspace(kx+.05,kx+.8,40),y+.045*np.sin(np.linspace(0,7,40)))
step=.73;y-=.36
bg.plot(*wav(y),color=TROUT_D,lw=3.0);bg.plot(*wav(y),color=TROUT,lw=2.3);kt('Rainbow trout present');y-=step
bg.plot(*wav(y),color=TROUT,lw=1.9,dashes=(2.6,1.5));kt('Reported, not recently confirmed');y-=step
bg.plot(*wav(y),color=TROUT,lw=2.0,ls=(0,(.01,1.75)),dash_capstyle='round');kt('Recorded, length not surveyed');y-=step
bg.plot(*wav(y),color=TROUT,lw=1.1);kt('Steelhead passage to the Bay');y-=step
c=[int(WS_COL['Alameda Creek'][i:i+2],16)/255 for i in(1,3,5)]
for k in range(12): bg.add_patch(Rectangle((kx+.05+k*.0125,y-.12+k*.0085),.75-k*.025,.24-k*.017,fc='none',ec=c,alpha=.62*(1-k/12)**1.4,lw=1.5))
kt('Historic range, by watershed');y-=step
bg.plot(*wav(y),color=WATER,lw=1.2);kt('Other streams');y-=step
bg.add_patch(Rectangle((kx+.05,y-.1),.75,.2,fc='#A6C2C8',ec=WATER,lw=.7));kt('Bay and reservoirs');y-=step
bg.plot([kx+.05,kx+.8],[y,y],color='#3B3527',lw=1.1,dashes=(7,2.4,1.4,2.4));kt('County line');y-=step
bg.plot([kx+.05,kx+.8],[y,y],color='#7A6450',lw=1);kt('Highway');y-=step
bg.plot([kx+.42],[y],marker='^',ms=7,mfc='#4A3A26',mec=HALO,mew=.6);kt('Summit');y-=.95
# scale and north
for u,n,dy,lab in ((1609.344,10,.0,'mi'),(1000,15,-.5,'km')):
    L=n*u/MPI;m=5
    for i in range(n//m): bg.add_patch(Rectangle((kx+.05+i*L*m/n,y+dy),L*m/n,.075,fc=INK if i%2==0 else HALO,ec=INK,lw=.7))
    for i in range(n//m+1): bg.text(kx+.05+i*L*m/n,y+dy+.12,f'{i*m}'+(f' {lab}' if i==n//m else ''),fontproperties=SEMI,fontsize=12.5,color=INK,ha='center' if i<n//m else 'center',va='baseline')
NY=y+.75
bg.add_patch(MP([(13.12,NY+.27),(13.02,NY-.13),(13.12,NY-.04)],fc=INK,ec=INK,lw=.6));bg.add_patch(MP([(13.12,NY+.27),(13.22,NY-.13),(13.12,NY-.04)],fc=HALO,ec=INK,lw=.6));bg.text(13.12,NY+.32,'N',fontproperties=CINB,fontsize=11,color=INK,ha='center',va='baseline')
print('key bottom',round(y-.5,2))
# habitat ------------------------------------------------------------------------------------------
hx,hr=14.25,23.0;y=YT;hd(hx,y,'Habitat');y-=.17;rule(hx,hr,y,1,.8);y-=.38
import matplotlib.colors as mc
items=[HAB[i] for i in HAB]
rng=np.random.default_rng(5)
from scipy.ndimage import gaussian_filter as gf
for i,(n,h,sp) in enumerate(items):
    q=gf(rng.standard_normal((24,72)),3);q/=np.abs(q).max();im=np.clip(np.array(mc.to_rgb(h))[None,None]*(1+.16*q[...,None]),0,1)
    bg.imshow(im,extent=[hx+.03,hx+.78,y-.17,y+.17],zorder=2,aspect='auto',interpolation='bicubic');bg.add_patch(Rectangle((hx+.03,y-.17),.75,.34,fc='none',ec=INK2,lw=.6,zorder=3))
    bg.text(hx+1.0,y,n,fontproperties=SEMI,fontsize=16.5,color=INK,va='center')
    bg.text(hx+3.55,y,sp,fontproperties=ITM,fontsize=14.6,color=INK2,va='center');y-=.76
bg.set_xlim(0,SH_W);bg.set_ylim(0,SH_H)
print('habitat bottom',round(y,2))
# sources ------------------------------------------------------------------------------------------
SRC=['Trout: SFPUC Alameda Creek Aquatic Resources Monitoring Report 2024\u201325 (2026); EBMUD (2026); 2026 Bay Area Steelhead Summit; EBRPD Nature Check (2022) and Jewel Lake report (2025); Friends of Sausal Creek (2023); Friends of Five Creeks (2026); Walnut Creek Watershed Council (2013, 2026); Contra Costa County Flood Control; Becker et al., San Francisco Estuary Watersheds Evaluation (2007); Leidy et al. (2005).',
 'Habitat: Alameda and Contra Costa Fine Scale Vegetation Map, CDFW ds3206 (2025); USFS CALVEG outside the two counties.  Terrain: USGS 3DEP.  Streams and watersheds: USGS NHDPlus HR.  Rainfall: PRISM 1971\u20132000 mean.  Projection: UTM zone 10N, 1:151,800.  Map by Peter Caprio, generated with Claude Code.']
for i,s in enumerate(SRC): bg.text(12,.93-i*.17,s,fontproperties=REG,fontsize=8.2,color=INK2,ha='center',va='baseline')

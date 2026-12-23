# Title, table, key, habitat legend, scale and sources. Runs inside 07_map.py.
t1,t2='The current Range of Rainbow Trout','in Contra Costa and Alameda Counties, California'
bg.text(12,34.42,t1,fontproperties=CINB,fontsize=50,color=INK,ha='center',va='center')
bg.text(12,33.42,t2,fontproperties=CINB,fontsize=41,color=INK,ha='center',va='center')
hd=lambda x,y,s:(bg.text(x,y,s,fontproperties=CINB,fontsize=20,color=INK,va='baseline'))
rule=lambda a,b,y,lw=.6,al=.6:bg.plot([a,b],[y,y],color=INK2,lw=lw,alpha=al)
REG=fp('cor',500);BOLD=fp('cor',700)
# watershed table ---------------------------------------------------------------------------------
xl,xr=1.0,8.1;y=8.45;hd(xl,y,'Watersheds')
cx=(5.15,6.62,xr)
for x,a,b in zip(cx,('Trout stream','Drainage','Rainfall'),('miles','sq mi','in / year')):
    bg.text(x,y+.19,a,fontproperties=BOLD,fontsize=12.5,color=INK2,ha='right',va='baseline');bg.text(x,y-.03,b,fontproperties=ITM,fontsize=12.5,color=INK2,ha='right',va='baseline')
y-=.17;rule(xl,xr,y,1,.8)
mi=rc[rc.status.isin(['present','reported'])].groupby('watershed').miles.sum();stt=rc[rc.status!='passage'].groupby('watershed').status.agg(lambda s:'present' if (s=='present').any() else 'reported')
pm=rc[rc.status=='present'].groupby('watershed').miles.sum()
tb=ws.copy();tb['st']=tb.name.map(stt).fillna('historic');tb['mi']=[pm.get(n,0) if s=='present' else mi.get(n,0) for n,s in zip(tb.name,tb.st)]
for st,ti in (('present','Trout present'),('reported','Trout reported, not recently confirmed'),('historic','Historic range only')):
    y-=.385;bg.text(xl,y,ti,fontproperties=ITA,fontsize=15,color=TROUT_D if st!='historic' else INK2,va='baseline')
    for r in tb[tb.st==st].sort_values(['mi','sqmi'],ascending=False).itertuples():
        y-=.338;c=[int(WS_COL[r.name][i:i+2],16)/255 for i in(1,3,5)]
        bg.add_patch(Rectangle((xl+.03,y-.02),.28,.18,fc=c,alpha=.55,ec=c,lw=.8))
        bg.text(xl+.45,y,r.name,fontproperties=SEMI,fontsize=15,color=INK,va='baseline')
        for x,v in zip(cx,(f'{r.mi:.1f}' if r.mi else '\u2013',f'{r.sqmi:,.0f}' if r.sqmi>=10 else f'{r.sqmi:.1f}',f'{r.rain_in:.0f}')):
            bg.text(x,y,v,fontproperties=SEMI,fontsize=15,color=INK,ha='right',va='baseline')
    y-=.10;rule(xl,xr,y,.5,.35)
print('table bottom',round(y,2));print(tb[['name','st','mi','sqmi','rain_in']].round(1).to_string())
# key ---------------------------------------------------------------------------------------------
kx=9.0;y=8.45;hd(kx,y,'Map key');y-=.17;rule(kx,13.35,y,1,.8);kt=lambda s:bg.text(kx+1.05,y,s,fontproperties=SEMI,fontsize=15,color=INK,va='center')
wav=lambda y:(np.linspace(kx+.05,kx+.8,40),y+.045*np.sin(np.linspace(0,7,40)))
step=.50;y-=.36
bg.plot(*wav(y),color=TROUT_D,lw=3.0);bg.plot(*wav(y),color=TROUT,lw=2.3);kt('Rainbow trout present');y-=step
bg.plot(*wav(y),color=TROUT,lw=1.9,dashes=(2.6,1.5));kt('Reported, not recently confirmed');y-=step
bg.plot(*wav(y),color=TROUT,lw=1.1);kt('Steelhead passage to the Bay');y-=step
c=[int(WS_COL['Alameda Creek'][i:i+2],16)/255 for i in(1,3,5)]
for k in range(12): bg.add_patch(Rectangle((kx+.05+k*.0125,y-.12+k*.0085),.75-k*.025,.24-k*.017,fc='none',ec=c,alpha=.62*(1-k/12)**1.4,lw=1.5))
kt('Historic range, by watershed');y-=step
bg.plot(*wav(y),color=WATER,lw=1.2);kt('Other streams');y-=step
bg.add_patch(Rectangle((kx+.05,y-.1),.75,.2,fc='#A6C2C8',ec=WATER,lw=.7));kt('Bay and reservoirs');y-=step
bg.plot([kx+.05,kx+.8],[y,y],color='#3B3527',lw=1.1,dashes=(7,2.4,1.4,2.4));kt('County line');y-=step
bg.plot([kx+.05,kx+.8],[y,y],color='#7A6450',lw=1);kt('Highway');y-=step
bg.plot([kx+.42],[y],marker='^',ms=7,mfc='#4A3A26',mec=HALO,mew=.6);kt('Summit');y-=.72
# scale and north
for u,n,dy,lab in ((1609.344,10,.0,'mi'),(1000,15,-.5,'km')):
    L=n*u/MPI;m=5
    for i in range(n//m): bg.add_patch(Rectangle((kx+.05+i*L*m/n,y+dy),L*m/n,.075,fc=INK if i%2==0 else HALO,ec=INK,lw=.7))
    for i in range(n//m+1): bg.text(kx+.05+i*L*m/n,y+dy+.12,f'{i*m}'+(f' {lab}' if i==n//m else ''),fontproperties=SEMI,fontsize=12.5,color=INK,ha='center' if i<n//m else 'center',va='baseline')
NY=y+.75
bg.add_patch(MP([(13.12,NY+.27),(13.02,NY-.13),(13.12,NY-.04)],fc=INK,ec=INK,lw=.6));bg.add_patch(MP([(13.12,NY+.27),(13.22,NY-.13),(13.12,NY-.04)],fc=HALO,ec=INK,lw=.6));bg.text(13.12,NY+.32,'N',fontproperties=CINB,fontsize=11,color=INK,ha='center',va='baseline')
print('key bottom',round(y-.5,2))
# habitat ------------------------------------------------------------------------------------------
hx,hr=14.25,23.0;y=8.45;hd(hx,y,'Habitat');y-=.17;rule(hx,hr,y,1,.8);y-=.38
import matplotlib.colors as mc
items=[HAB[i] for i in HAB]
rng=np.random.default_rng(5)
from scipy.ndimage import gaussian_filter as gf
for i,(n,h,sp) in enumerate(items):
    q=gf(rng.standard_normal((24,72)),3);q/=np.abs(q).max();im=np.clip(np.array(mc.to_rgb(h))[None,None]*(1+.16*q[...,None]),0,1)
    bg.imshow(im,extent=[hx+.03,hx+.78,y-.125,y+.125],zorder=2,aspect='auto',interpolation='bicubic');bg.add_patch(Rectangle((hx+.03,y-.125),.75,.25,fc='none',ec=INK2,lw=.6,zorder=3))
    bg.text(hx+1.0,y,n,fontproperties=SEMI,fontsize=15.5,color=INK,va='center')
    bg.text(hx+3.45,y,sp,fontproperties=ITM,fontsize=14.2,color=INK2,va='center');y-=.488
bg.set_xlim(0,SH_W);bg.set_ylim(0,SH_H)
print('habitat bottom',round(y,2))
# sources ------------------------------------------------------------------------------------------
SRC=['Trout: SFPUC Alameda Creek Aquatic Resources Monitoring Report 2024\u201325 (2026); EBMUD (2026); 2026 Bay Area Steelhead Summit; EBRPD Nature Check (2022) and Jewel Lake report (2025); Friends of Sausal Creek (2023); Friends of Five Creeks (2026); Becker et al., San Francisco Estuary Watersheds Evaluation (2007); Leidy et al. (2005).',
 'Habitat: Alameda and Contra Costa Fine Scale Vegetation Map, CDFW ds3206 (2025); USFS CALVEG outside the two counties.  Terrain: USGS 3DEP.  Streams and watersheds: USGS NHDPlus HR.  Rainfall: PRISM 1971\u20132000 mean.  Projection: UTM zone 10N, 1:157,500.  Map by Peter Caprio, generated with Claude Code.']
for i,s in enumerate(SRC): bg.text(12,.93-i*.17,s,fontproperties=REG,fontsize=8.2,color=INK2,ha='center',va='baseline')

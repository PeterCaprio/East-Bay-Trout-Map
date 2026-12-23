"""Static instances of the bundled variable fonts (matplotlib cannot read variable axes)."""
from fontTools.ttLib import TTFont
from fontTools.varLib.instancer import instantiateVariableFont
from matplotlib.font_manager import FontProperties
from pathlib import Path
F=Path(__file__).resolve().parents[1]/'fonts';O=F/'static';O.mkdir(exist_ok=True)
SRC={'cin':'cinzel_Cinzel[wght].ttf','cor':'cormorantgaramond_CormorantGaramond[wght].ttf','ita':'cormorantgaramond_CormorantGaramond-Italic[wght].ttf'}
def lining(t):
    "make lining figures the default, since matplotlib has no switch for them"
    if 'GSUB' not in t:return
    g=t['GSUB'].table;sub={}
    for f in g.FeatureList.FeatureRecord:
        if f.FeatureTag=='lnum':
            for i in f.Feature.LookupListIndex:
                for st in g.LookupList.Lookup[i].SubTable: sub.update(getattr(getattr(st,'ExtSubTable',st),'mapping',{}))
    for c in t['cmap'].tables:
        for u in range(48,58):
            if c.cmap.get(u) in sub:c.cmap[u]=sub[c.cmap[u]]
def fp(face,w):
    p=O/f'{face}-{w}.ttf'
    if not p.exists(): t=instantiateVariableFont(TTFont(F/SRC[face]),{'wght':w});lining(t);t.save(p)
    return FontProperties(fname=str(p))

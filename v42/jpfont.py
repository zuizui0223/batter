"""Build a local TrueType glyph subset to avoid CFF/Type42 incompatibility in PDF readers."""
from fontTools.ttLib import TTFont
from fontTools.fontBuilder import FontBuilder
from fontTools.pens.cu2quPen import Cu2QuPen
from fontTools.pens.ttGlyphPen import TTGlyphPen
from pathlib import Path
import tempfile
tmp=tempfile.TemporaryDirectory()
def local_font(directory,style):
    orig=TTFont(directory/f'NotoSansCJK-{style}.ttc',fontNumber=0)
    codepoints={ord(c) for c in Path('report.py').read_text()}|set(range(32,127))|{0x2212,0xB0,0xB2}
    cmap={c:g for c,g in orig.getBestCmap().items() if c in codepoints}
    order=['.notdef']+sorted(set(cmap.values()))
    fb=FontBuilder(orig['head'].unitsPerEm,isTTF=True)
    fb.setupGlyphOrder(order)
    gs=orig.getGlyphSet(); shapes={}
    for g in order:
        p=TTGlyphPen(None);gs[g].draw(Cu2QuPen(p,1,reverse_direction=True));shapes[g]=p.glyph()
    fb.setupCharacterMap(cmap)
    fb.setupGlyf(shapes)
    fb.setupHorizontalMetrics({g:orig['hmtx'][g] for g in order})
    a=orig['hhea'].ascent;d=orig['hhea'].descent
    fb.setupHorizontalHeader(ascent=a,descent=d)
    fb.setupOS2(sTypoAscender=a,sTypoDescender=d,usWinAscent=a,usWinDescent=-d,usWeightClass=700 if style=='Bold' else 400)
    fb.setupNameTable({'familyName':'ReportJP','styleName':style,'psName':'ReportJP-'+style,'fullName':'ReportJP '+style,'copyright':orig['name'].getDebugName(0) or '', 'licenseDescription':'SIL Open Font License 1.1'})
    fb.setupPost()
    f=Path(tmp.name)/(style+'.ttf');fb.save(str(f))
    return str(f)

"""Fixed Japanese brief for the recorded 2026-12-18 results, figures drawn from CSV."""
from analysis import *
from jpfont import local_font
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt,font_manager as fm
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
mpl.rcParams.update({'pdf.fonttype':42,'axes.unicode_minus':False})
fd=Path(os.environ.get('CJK_DIR','/usr/share/fonts/opentype/noto'))
jp,bd=[fm.FontProperties(fname=local_font(fd,j)) for j in ['Regular','Bold']]
navy='#102D43';textgray='#425D71';teal='#007B70';red='#AD4923';pale='#E7F3EF';gray='#D3E0E5';mid='#8096A4'
def T(x,y,msg,size=10,col=navy,b=False,align='left'):
    return F.text(x,y,msg,fontsize=size,color=col,fontproperties=bd if b else jp,va='top',ha=align)
def line(y):
    F.add_artist(Line2D([.065,.935],[y,y],transform=F.transFigure,lw=.8,color=gray))
def body(y,*txt,dy=.0235,sz=9.55):
    for i,t in enumerate(txt):T(.066,y-i*dy,t,sz,textgray)
def title(y,t):T(.065,y,t,13,navy,True)
def start(pg,rubric,head,sub):
    global F
    F=plt.figure(figsize=(8.27,11.69),facecolor='white')
    T(.065,.965,'BAT VERTICAL   /   06       '+rubric,9,teal,True)
    T(.935,.965,'2026.12.18      •     0%d / 03'%pg,9,textgray,True,'right')
    line(.939)
    T(.062,.921,head,19.2,navy,True)
    body(.871,sub,sz=9.8)
    line(.058);T(.065,.047,'新熱帯の森林性コウモリ   /   鉛直分布と翼の形態',8.3,textgray)
    T(.935,.047,'既存資料を用いた探索解析     •     v6',8.3,textgray,True,'right')
def end():
    pdf.savefig(F);plt.close(F)
def table(y,x,cols,rows,gap=.032,hi=-1,fs=9.4):
    for i,(row,vals) in enumerate(enumerate([cols]+rows)):
        top=y-i*gap
        if i==hi+1 and i>0:F.add_artist(Rectangle((.065,top-gap+.007),.87,gap,transform=F.transFigure,color=pale,zorder=-5))
        for j,item in enumerate(vals):T(x[j],top,item,fs if i else fs-.6,teal if i==0 else navy,(i==0 or i==hi+1),('left' if j==0 else 'right'))
        line(top-gap+.007)
def axis(a):
    a.spines[:].set_visible(False);a.tick_params(length=0,labelsize=8.4,colors=textgray,pad=6)
    a.set_axisbelow(True);a.grid(axis='x',color=gray,lw=.55)
def one():
    start(1,'地域の候補種との比較','翼と鉛直利用の両方で、種は離れているか',
          '同じ食性の種がともに捕獲された森林で、種間差が周辺の候補種から選ぶ場合より大きいかを調べた。')
    T(.066,.811,'2 / 11 森林',21,teal,True)
    T(.35,.813,'両方の差が期待を上回ったのは Amanã と Madre Selva。',11.2,navy,True)
    T(.35,.78,'翼指比では8森林、上層捕獲割合では4森林で期待を上回った。',9.4,textgray)
    line(.742)
    title(.718,'森林ごとの種間差から、地域の候補種による期待値を引いた結果')
    body(.683,'右にあるほど期待より離れている。2つの図の横軸は単位が異なる。緑色の行では両方がプラス。',sz=9.1)
    z=pd.read_csv(R/'forest.csv').query("scenario=='main' and group=='pooled'").sort_values('q_diff',ascending=False)
    assert len(z)==11
    T(.397,.638,'翼指比の対数差',9.8,teal,True,'center');T(.785,.638,'上層割合の差（ポイント）',9.8,teal,True,'center')
    yy=np.arange(len(z))
    for j,(key,k,x,w,lim,ticks) in enumerate([('d_diff',1,.247,.303,.035,[-.03,0,.03]),('q_diff',100,.633,.299,25,[-20,0,20])]):
        a=F.add_axes([x,.348,w,.255]);axis(a)
        a.set_xlim(-lim,lim);a.set_ylim(10.5,-.5);a.axvline(0,color=mid,lw=.9)
        a.set_yticks(yy,[v.replace('_',' ').replace('Amana','Amanã') for v in z.forest] if j==0 else [])
        a.set_xticks(ticks,[('+' if t>0 else '')+str(t) for t in ticks])
        for i,(_,r) in enumerate(z.iterrows()):
            v=r[key]*k;c=teal if v>0 else red
            if r.d_diff>0 and r.q_diff>0:a.axhspan(i-.45,i+.45,color=pale,zorder=-3)
            a.plot([0,v],[i,i],color=c,lw=1.7)
            a.scatter(v,i,s=39,color=c,edgecolor='white',linewidth=.55,zorder=3)
    table(.289,[.07,.52,.66,.81,.927],['同じ食性内の平均種間差','観測','期待','差','片側 p'],[
        ['翼指比の対数差','0.03983','0.03632','+0.00351','0.260'],
        ['上層割合の差（ポイント）','30.27','31.82','−1.56','0.664']],gap=.031)
    body(.185,'15森林から条件を満たす11森林・15種を抽出。検証地から1,500 km以内の別の森林で記録がある種を',
          '候補とし、記録森林数が多い種ほど選ばれやすくした。上層割合は候補種すべてで他森林の値を用いた。',
          '両方の過分散を調べる検定では p = 0.664。観測値と期待値の差は丸める前に計算している。',sz=9.25)
    end()
def two():
    start(2,'現地の捕獲記録','翼指比は、同じ食性の種の上下順と対応する',
          '第3指が第5指に対して長い種ほど上層での捕獲割合が高いかを、同じ森林の種どうしで確かめた。')
    title(.806,'どの種を比較に含めるかで、一致率は変わる')
    table(.761,[.07,.49,.612,.748,.927],['比較対象','森林数','種数','延べ比較','順位の一致率'],[
        ['地域比較と同じ種の組み合わせ','11','15','103','68.1%'],
        ['現地で2種以上の食性群すべて','12','25','233','72.4%'],
        ['現地で3種以上の食性群に限定','9','25','228','78.8%']],gap=.034,hi=0)
    body(.614,'上層割合が同率の組を除き、食性群内の種対、森林内の群、森林の順に等重みにした。地域比較と同じ',
         '対象では、単純に数えると103比較中74件が一致。12森林の集計から Carollia 属を外すと59.1%になった。',
         '同じ種が複数の比較に含まれる。これは既存記録での対応であり、新しい種に対する予測精度は未確定。',sz=9.15)
    line(.53)
    title(.507,'同じ2種で、上下順が保たれても差の大きさが変わる例')
    body(.467,'動物食の Phyllostomus elongatus と P. hastatus。翼指比の対数はそれぞれ0.268と0.409。',sz=9.3)
    T(.303,.432,'●   P. elongatus',9.5,navy,True);T(.605,.432,'◆   P. hastatus',9.5,teal,True)
    z=pd.read_csv(R/'local_pairs.csv').query("s1=='phyllostomus_elongatus' and s2=='phyllostomus_hastatus'").sort_values('diff_q',ascending=False)
    a=F.add_axes([.258,.252,.553,.147]);axis(a);a.set_ylim(3.5,-.5);a.set_xlim(-3,103)
    a.set_yticks(range(4),[v.replace('_',' ').replace('Amana','Amanã') for v in z.forest]);a.set_xticks([0,25,50,75,100],['0%','25%','50%','75%','100%'])
    T(.919,.412,'差（pt）',8.4,textgray,True,'right')
    for i,(_,r) in enumerate(z.iterrows()):
        l,h=100*r.q1,100*r.q2
        a.plot([l,h],[i,i],lw=2,color='#9AB8BF')
        a.scatter(l,i,s=52,color=navy,zorder=3);a.scatter(h,i,s=47,marker='D',color=teal,zorder=3)
        a.text(121,i,'%.1f'%(h-l),va='center',ha='right',fontsize=9.4,color=navy)
    body(.191,'横軸は捕獲努力量をそろえた上層割合。4森林とも P. hastatus のほうが高い。Madre Selva は種ごとに',
         '調査の平均を使用。両種がそろう調査だけなら差は9.2ポイント。P. elongatus の翼測定は1標本である。',
         'この例からは、他の森林でも2種が同じ幅で分かれるとは言えない。',sz=9.25)
    end()
def three():
    start(3,'頑健性と進化的解釈','形質置換を判断するために必要な比較',
          '現地にいる種の上下順と、地域のどの種がともに記録されるかは、異なる過程を反映しうる。')
    title(.804,'候補種を選ぶ範囲を変えても、両方が離れる証拠は弱い')
    sel=pd.read_csv(R/'regional.csv').query("group=='pooled'").set_index(['scenario','axis'])
    rows=[]
    for key,lab in [('r1000','1,000 km'),('main','1,500 km'),('r2500','2,500 km'),('all','距離制限なし')]:
        r=sel.loc[(key,'d')];s=sel.loc[(key,'q')]
        rows.append([lab,str(int(r.forests)),f'{r.difference:+.5f}',f'{100*s.difference:+.2f}',f'{r.p_both_high:.3f}'])
    table(.76,[.07,.39,.563,.781,.928],['候補の範囲','森林数','翼の差','上層割合の差（pt）','両方の p'],rows,gap=.031,hi=1)
    body(.588,'表は観測から期待を引いた値。候補の範囲に応じて対象も変わる。別の検証では各種の記録森林数と',
          '各森林の食性別種数を保って種の組み合わせを変えた。両軸の過分散の検定は12森林で p = 0.195。',sz=9.2)
    line(.522)
    title(.498,'現地の記録でも、同じ食性の種が上下に離れる証拠は弱い')
    body(.456,'8森林の現地記録について、果実食と動物食の種数を保ち、食性を割り当て直した。同じ種は全森林で',
         '同じ食性になるようにすると、条件を満たす割り当ては66通り。上層割合の平均種間差は観測40.27、',
         '期待38.54ポイント（片側 p = 0.379）。翼指比の対数差は観測0.0772、期待0.0843（片側 p = 0.636）。',
         '同じ森林の種を使った比較なので、周辺の候補種を使う1ページ目とは基準が異なる。',sz=9.25)
    line(.342)
    title(.318,'同所と異所で、同じ種の翼がどれだけ違うか')
    body(.276,'翼指比を比較できる同属15種対を調べた。両種を記録した森林、片方だけを記録した森林、残る一方',
         'だけを記録した森林が各2か所以上ある種対はゼロ。片方が捕獲されなかった森林で不在は確定できない。',
         '翼指比には種ごとの平均値を使った。競争に伴う進化的な分化を判定するには、採集地点・性別・個体を',
         '両指長に結び付け、同所・異所の比較で環境や資源の違いを考慮する必要がある。',sz=9.2)
    body(.14,'対象は上層と下層の捕獲割合。実際の飛行高度や餌の共有度は未測定。食性は果実50%以上と植物20%以下。',
         '出典・計算方法・不確実性は同梱の README_ja.md に記載した。',sz=8.8)
    end()
with PdfPages('BatVertical_dispersion_v6.pdf',metadata={'Title':'翼指比と鉛直利用の過分散を検証する','Author':'BatVertical'}) as pdf:
    one();two();three()

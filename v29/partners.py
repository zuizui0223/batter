"""Apply v28's matched-focal contrast to the two seasons, retaining both rosters."""
from samples import *
from itertools import permutations

def coefficients(ratios):
    # One row per species-label permutation. Rows whose coefficient matrix
    # has no eligible anchor are excluded, never assigned a score of zero.
    a=ratios[:,:,None]
    b=ratios[:,None,:]
    near=np.maximum(a,b)<=1.05*np.minimum(a,b)+1e-12
    result=np.zeros(near.shape)
    directions=np.zeros(near.shape[:2])
    for direction in (b<a,b>a):
        left=near&direction;right=(~near)&direction
        n=left.sum(2);m=right.sum(2)
        ok=(n>0)&(m>0)
        result+=(right/np.maximum(m,1)[:,:,None]-left/np.maximum(n,1)[:,:,None])*ok[:,:,None]
        directions+=ok
    anchors=(directions>0).sum(1)
    result/=np.maximum(directions,1)[:,:,None]
    result/=np.maximum(anchors,1)[:,None,None]
    assert np.allclose(result.sum((1,2)),0)
    return result.reshape(len(result),-1),directions,anchors

def manual(t,G):
    near=[];far=[]
    for i,x in enumerate(t):
        data=[]
        for side in [1,-1]:
            p=[];q=[]
            for j,y in enumerate(t):
                if (y-x)*side<=0:continue
                (p if abs(np.log(x/y))<=np.log(1.05)+1e-12 else q).append(G[i,j])
            if p and q:data.append([np.mean(p),np.mean(q)])
        if data:
            h,k=np.mean(data,axis=0)
            near.append(h);far.append(k)
    return np.mean(near),np.mean(far)
out=[];support=[]
for cut in [5,10]:
    data,ratio=amana(cut)
    for group,mask in [('all',data.ratio.notna()),('two_vouchers',data.vouchers>=2),('no_Tonatia',data.ratio.notna()&~data.index.str.startswith('tonatia_'))]:
        d=data[mask]
        if len(d)<3:continue
        t=d.ratio.to_numpy()
        mat,directions,anchors=coefficients(np.array(list(permutations(t))))
        for i,key in enumerate(d.index):
            support.append(dict(cut=cut,group=group,taxon=key,n_directions=directions[0,i]))
        if not anchors[0]:continue
        for mode,r in [('effort',ratio),('raw',(1,1))]:
            vals=[];sim=[]
            for y in metrics(d,r):
                G=abs(y[:,None]-y)
                n,f=manual(t,G)
                trial=mat@G.ravel()
                assert np.isclose(f-n,trial[0])
                vals.extend([n,f,f-n]);sim.append(trial)
            contrast=(sim[0]-sim[1])[anchors>0]
            out.append([cut,group,mode,len(d),anchors[0],int(directions[0].sum()),*vals,contrast[0],len(contrast),
                        (contrast>=contrast[0]-1e-9).mean(),(abs(contrast)>=abs(contrast[0])-1e-9).mean()])
tab=pd.DataFrame(out,columns='cut group mode keys anchors units near_low far_low diff_low near_high far_high diff_high contrast assignments upper abs_tail'.split())
tab.to_csv(root/'partners.csv',index=False)
pd.DataFrame(support).to_csv(root/'partner_support.csv',index=False)
print(tab.round(3).to_string(index=False))

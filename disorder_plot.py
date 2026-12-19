from rough import root,np,pd
import matplotlib.pyplot as plt
data=pd.concat([pd.read_csv(root/f'rough_{k}.csv') for k in ('fine','margin','stress')])
data=data.drop_duplicates(['seed','target','rms'])
stats=data.groupby(['target','rms']).agg(trials=('path','size'),paths=('path','sum'),mean_access=('access','mean'),max_access=('access','max'))
assert stats.trials.eq(24).all()
stats.to_csv(root/'disorder_summary.csv')
print(stats.round(4))
pin=pd.read_csv(root/'pinholes.csv').query('grid==120 and spacing==10')
counts=pin.groupby('depth').agg(paths=('path','sum'),access=('access','mean'))
fig,axes=plt.subplots(1,3,figsize=(12.5,4.45))
fig.subplots_adjust(left=.065,right=.98,bottom=.23,top=.77,wspace=.35)
fig.suptitle("When can water reach the glass?",fontsize=17,fontweight='bold',y=.97)
for p,c,m in zip([.65,.625,.60],['#a34226','#335486','#00796b'],['o','s','^']):
    s=stats.loc[p].loc[.08:]
    for ax,y in zip(axes,[s.paths,100*s.mean_access]):
        ax.plot(s.index,y,color=c,marker=m,lw=2,label=f'{100*p:g}% void',markersize=7)
        ax.set_xticks(s.index)
        ax.set_xlabel("Disorder amplitude (model units)")
axes[0].set(title="Films with a path to glass",ylabel="Count out of 24",ylim=(-1,25),yticks=range(0,25,6))
axes[1].set(title="Pore volume open to water",ylabel="Mean accessible fraction (%)",ylim=(0,100))
axes[1].legend(frameon=False,fontsize=9)
ax=axes[2]
bars=ax.bar(range(5),100*counts.paths/256,color='#335486',width=.62)
ax.bar_label(bars,labels=[f"{x}/256" for x in counts.paths],fontsize=9,padding=3)
ax.set(xticks=range(5),xticklabels=[f'{d/6*100:.1f}' for d in counts.index],title="Sparse pinholes at 65% void",ylabel="Placements with a path (%)",xlabel="Depth drilled (% of film)",ylim=(0,115))
for ax in axes:
    ax.set_axisbelow(True)
    ax.grid(axis='y',alpha=.18)
    ax.spines[['right','top']].set_visible(False)
fig.text(.065,.04,"Six periods thick. The first two plots use matched wall variations. The last tests one bore per 10 × 10 periods in an otherwise ideal film.",fontsize=10)
fig.savefig(root/'disorder.png',dpi=140)

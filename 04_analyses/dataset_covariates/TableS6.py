# Table S6: Q_c of each unit in each dataset, with dataset clade and unit region, written into the Additional file 2 workbook.
# Usage: python TableS6.py <New_Escherichia_coli folder> <Additional file 2 .xlsx>
import pandas as pd, numpy as np, openpyxl, copy
import sys; U=sys.argv[1].rstrip('/')+'/'   # New_Escherichia_coli folder
raw=pd.read_csv(U+'FigureS9B_scheme2/Raw_Weighted_Top5PCT_withModularity_PCC1_scheme2_units.csv')
X=pd.read_csv(U+'Figure6_scheme2_2026-12-17/Figure6_Heatmap_Matrix_Ordered_scheme2.csv',index_col=0)
ur=pd.read_csv(U+'Figure6_scheme2_2026-12-17/Unit_Region_Mapping_scheme2.txt',sep='\t').set_index('Unit')
cl=pd.read_csv(U+'Figure6_scheme2_2026-12-17/Dataset_Clade_Mapping_scheme2.txt',sep='\t').set_index('Dataset').Clade
r=raw.set_index(['Dataset','Community'])
rows=[]
for ds in X.index:
    for u in X.columns:
        q=r.loc[(ds,u)]; n=int(q.Valid_Nodes); Q=q.Modularity; size=int(ur.Module_size[u])
        if n<3: st='NA: fewer than 3 unit genes in dataset network'; Q=None; qn=None
        elif not Q>0: st='NA: Qc <= 0'; qn=None
        else: st='included'; qn=Q/size**1.525
        sc=X.at[ds,u]; rows.append([ds,cl[ds],u,ur.parent[u],ur.Region[u],ur.SubRegion[u],size,n,(None if Q is None or (isinstance(Q,float) and np.isnan(Q)) else float(Q)),qn,st,0.0 if np.isnan(sc) else float(sc)])
assert all((rw[10]=='included')==(not np.isnan(X.at[rw[0],rw[2]])) for rw in rows)
wb=openpyxl.load_workbook(sys.argv[2]); ws=wb['Supp. Table S6']
st1=copy.copy(ws.cell(1,1)._style); sth=[copy.copy(ws.cell(2,c)._style) for c in range(1,12)]; std=[copy.copy(ws.cell(3,c)._style) for c in range(1,12)]
fmt=[ws.cell(3,c).number_format for c in range(1,12)]
ws.delete_rows(1, ws.max_row)
hdr=['Dataset','Clade','Unit','Parent_module','Region','SubRegion','Unit_size','Valid_Nodes','Q_c','Qc_normalized','Status','Scaled_value']
c=ws.cell(1,1,'Dataset-specific modularity of the 152 core network units (modules and submodules with >= 5 genes) underlying Figure 6, with clade, region and subregion assignments.'); c._style=st1
for j,h in enumerate(hdr):
    c=ws.cell(2,j+1,h); c._style=sth[min(j,10)]
for i,rw in enumerate(rows):
    for j,v in enumerate(rw):
        c=ws.cell(3+i,j+1,v); c._style=std[min(j,10) if j<3 else min(j-1,10) if j>3 else 2]
end=3+len(rows)+1
notes=['Notes (updated 2026-12-21):',
'Units: the 152 core-network units with >= 5 genes used in Figure 6 (112 unsplit modules and 40 submodules of the 11 modules with > 20 genes); Parent_module gives the original module.',
'Clade, Region and SubRegion follow Figure 6 (Clade 1 n = 36, Clade 2 n = 43, Clade 3 n = 27 datasets; Region 1 n = 36, Region 2 n = 57, Region 3 n = 59 units).',
'Q_c = E_c/m - (K_c/2m)^2 in each dataset network (edges with FDR < 0.05, top 5% by |PCC|, weighted by |PCC|); Valid_Nodes = unit genes present in that network.',
'Qc_normalized = Q_c / Unit_size^1.525 (size exponent refitted on the 152 units, Figure S11). Scaled_value = min-max scaled log10(Qc_normalized + 1e-6), the value shown in Figure 6; 0 where Status is NA.']
for i,t in enumerate(notes):
    c=ws.cell(end+i,1,t); c.font=openpyxl.styles.Font(bold=(i==0))
wb.save(sys.argv[2])
import collections; print(len(rows), collections.Counter(rw[10] for rw in rows), collections.Counter(cl[d] for d in X.index))

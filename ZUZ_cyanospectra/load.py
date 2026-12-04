import openpyxl, numpy as np, pandas as pd, re
import os
UP=os.environ.get("IZRAEL_DATA",".").rstrip("/")+"/"
def load(fname, header_row, first_data_row):
    ws=openpyxl.load_workbook(UP+fname,data_only=True)["Sheet1"]
    hdr=[c.value for c in ws[header_row]]
    notes=[c.value for c in ws[1]] if header_row==2 else [None]*len(hdr)
    rows=[[c.value for c in r] for r in ws.iter_rows(min_row=first_data_row,max_row=ws.max_row)]
    df=pd.DataFrame(rows)
    wl=df[0].astype(float).values
    out={}; dil={}
    for j,h in enumerate(hdr):
        if j==0 or h is None: continue
        out[str(h).strip()]=df[j].astype(float).values
        n=notes[j]
        dil[str(h).strip()]= 10 if (n and "10x" in str(n)) else 2 if (n and "2x" in str(n)) else 1
    return wl,out,dil
WC=load("Whole_cell_spectra_Izrael.xlsx",1,2)
PB=load("Phycobilisomes_izrael.xlsx",2,3)
CH=load("Chl__car_Izrael.xlsx",1,2)
def at(wl,y,w): return float(y[int(np.argmin(abs(wl-w)))])

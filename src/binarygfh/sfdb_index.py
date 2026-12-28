"""Build reusable exact SFDB header indices on a submit/data-access host.

No filename-time heuristic: indices record actual GPS, tbase and byte offsets.
Only selected master files are copied to each GFAL worker.
"""
import argparse
from pathlib import Path
import numpy as np
from .storage import (backend,check_if_file_exists,list_files,materialize,
                      make_storage,use_storage,DEFAULT_ROOT,DEFAULT_URL)


def build_index(directory,output,reader=None):
    if reader is None:
        from gwosc_cw.sfdb import sfdb_read_an_FFT as reader
    directory=Path(directory).absolute()
    files=list_files(directory,"*.SFDB09")
    if not files: raise FileNotFoundError(f"No SFDB09 files in {directory}")
    names=[]; sizes=[]; gps=[]; tbase=[]; offsets=[]; file_ids=[]
    for i,path in enumerate(files):
        exists,nonempty,size=check_if_file_exists(path)
        if not (exists and nonempty): raise ValueError(f"Empty or missing SFDB: {path}")
        names.append(path.name); sizes.append(size)
        if i==0 or (i+1)%100==0 or i+1==len(files):
            print(f"Indexing SFDB {i+1}/{len(files)}",flush=True)
        with materialize(path,expected_size=size).open("rb") as f:
            while True:
                pos=f.tell()
                h,*_=reader(f,want_sft=False)
                if h==0: break
                gps.append(h.gps_sec); tbase.append(h.tbase); offsets.append(pos); file_ids.append(i)
    if not gps or len(set(gps))!=len(gps):
        raise ValueError("Empty SFDB index or duplicate master GPS times")
    order=np.argsort(gps)
    output=Path(output)
    output.parent.mkdir(parents=True,exist_ok=True)
    with output.open("xb") as f:
        np.savez_compressed(f,directory=str(directory),names=np.asarray(names),sizes=np.asarray(sizes,np.int64),
                            gps=np.asarray(gps,np.float64)[order],tbase=np.asarray(tbase,np.float64)[order],
                            offsets=np.asarray(offsets,np.int64)[order],file_ids=np.asarray(file_ids,np.int64)[order])
    print(f"Saved {output}: {len(gps)} master FFTs")


def read_index(directory,path):
    directory=Path(directory).absolute()
    with np.load(path,allow_pickle=False) as d:
        if str(d["directory"])!=str(directory):
            raise ValueError(f"SFDB index directory mismatch: {path}")
        files=[directory/str(n) for n in d["names"]]
        if files!=list_files(directory,"*.SFDB09"):
            raise ValueError(f"SFDB inventory changed; rebuild {path}")
        sizes=dict(zip(files,map(int,d["sizes"])))
        records=[(float(t),float(b),files[int(i)],int(pos)) for t,b,i,pos in
                 zip(d["gps"],d["tbase"],d["file_ids"],d["offsets"])]
    if not records or len({r[0] for r in records})!=len(records):
        raise ValueError("Invalid SFDB index")
    return records,sizes


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory")
    p.add_argument("output")
    p.add_argument("--storage",choices=("filesystem","gfal"),default="filesystem")
    p.add_argument("--storage-root",default=DEFAULT_ROOT)
    p.add_argument("--storage-url",default=DEFAULT_URL)
    p.add_argument("--gfal-wrapper")
    p.add_argument("--storage-cache")
    a=p.parse_args()
    with use_storage(make_storage(vars(a))):
        build_index(a.directory,a.output)


if __name__=="__main__":
    main()

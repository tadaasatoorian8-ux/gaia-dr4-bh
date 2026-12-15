import sqlite3,csv,sys
for sid in (5934823747119496448,5933162002741062528):
    src=sqlite3.connect("file:C:/gaia-dr4-bh/data/state.sqlite?mode=ro",uri=True)
    dst=sqlite3.connect("C:/gaia-dr4-bh/snapshots/row_%d.sqlite"%sid)
    src.backup(dst)
    dst.execute("delete from results where source_id<>?",(sid,)); dst.commit(); dst.execute("vacuum"); print(sid,dst.execute("select count(*) from results").fetchone()); dst.close()
    with open("C:/gaia-dr4-bh/data/targets.csv",newline="") as f, open("C:/gaia-dr4-bh/snapshots/target_%d.csv"%sid,"w",newline="") as o:
        rd=csv.reader(f); h=next(rd); w=csv.writer(o); w.writerow(h)
        for r in rd:
            if r[0]==str(sid): w.writerow(r); print("target found")

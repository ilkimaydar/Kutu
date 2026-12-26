"""PLAN_M.md: finished steps of a part are kept in the file named by BOX_STATE, outside the result folder, and are taken over if the job is started again on the same machine. A step that failed or was stopped by the clock is not kept and runs again."""
import os, pickle
FILE, FIN = os.environ.get("BOX_STATE", ""), []
def take(say, **stores):
    if not FILE or not os.path.exists(FILE): return
    o = pickle.load(open(FILE, "rb")); FIN.extend(o.pop("finished")); [stores[k].update(v) for k, v in o.items()]; stores["res"].update(stopped=[], failed=[]); say("TAKEN OVER, finished before:", FIN)
def troubles(res): return len(res["stopped"]) + len(res["failed"])
def keep(step, **stores):
    FIN.append(step)
    if not FILE: return
    with open(FILE + ".new", "wb") as f: pickle.dump(dict(stores, finished=list(FIN)), f, protocol=4)
    os.replace(FILE + ".new", FILE)

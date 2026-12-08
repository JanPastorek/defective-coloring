import sys, json, time
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify_candidates import parse, edges_of, check_torus, defective_cpsat, defective_sat, check_defective, edge_level, has_k7
for line in open(sys.argv[1]):
    rot, alpha = parse(line); n=len(rot); E=edges_of(rot)
    t=time.time(); ok,why=check_torus(rot)
    a1,c1=defective_cpsat(n,E,(0,1,1,1)); a2,c2=defective_sat(n,E,(0,1,1,1))
    assert a1==a2
    if a1: assert check_defective(n,E,(0,1,1,1),c1) and check_defective(n,E,(0,1,1,1),c2)
    print(json.dumps({"tag":line.split('\t')[0],"n":n,"torus":ok,"why":why,"A_0111":a1,"K7":has_k7(n,E),"edge_minM":edge_level(n,E),"secs":round(time.time()-t,2)}),flush=True)

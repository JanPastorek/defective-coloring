import os
import json
import logging
from concurrent.futures import ProcessPoolExecutor

import networkx as nx
import matplotlib.pyplot as plt
from ortools.sat.python import cp_model


# ---------- Logging ----------

LOG_FILE = "solver.log"
CHECKPOINT_FILE = "checkpoint.json"
INFEASIBLE_FILE = "infeasible.jsonl"

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    handlers=[
        logging.FileHandler(LOG_FILE, mode="a"),
        logging.StreamHandler()
    ],
)
logger = logging.getLogger(__name__)


# ---------- Checkpoint helpers ----------

def load_checkpoint(path=CHECKPOINT_FILE):
    if not os.path.exists(path):
        return {}
    try:
        with open(path, "r") as f:
            data = json.load(f)
        logger.info("Loaded checkpoint from %s", path)
        return data
    except Exception:
        logger.exception("Failed to load checkpoint; starting fresh.")
        return {}


def save_checkpoint(progress, path=CHECKPOINT_FILE):
    tmp_path = path + ".tmp"
    with open(tmp_path, "w") as f:
        json.dump(progress, f)
    os.replace(tmp_path, path)
    logger.info("Checkpoint saved to %s", path)


def progress_key(defect, n):
    return f"{defect}::{n}"


# ---------- Solver ----------

def is_mixed_defect_colorable_graph6(g, defects, verbose=True):
    if isinstance(g, str):
        G = nx.from_graph6_bytes(g.encode())
    else:
        G = g

    k = len(defects)
    n = len(G)
    model = cp_model.CpModel()

    # variables
    x = {(v, c): model.NewBoolVar(f"x_{v}_{c}") for v in range(n) for c in range(k)}

    # each vertex exactly one color
    for v in range(n):
        model.Add(sum(x[(v, c)] for c in range(k)) == 1)

    # defect constraints
    for v in range(n):
        deg = G.degree[v]
        for c in range(k):
            lhs = sum(x[(u, c)] for u in G.neighbors(v))
            model.Add(lhs <= defects[c] + deg * (1 - x[(v, c)]))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = 30
    solver.parameters.num_search_workers = 1

    status = solver.Solve(model)

    return status in (cp_model.OPTIMAL, cp_model.FEASIBLE), None


# ---------- Parsing ----------

def parse_line(line):
    line = line.strip()
    if not line or line[0] == '#':
        return None

    parts = line.split()
    n = int(parts[0])
    neighbor_lists = parts[1].split(',')

    def letter_to_index(c):
        if 'a' <= c <= 'z':
            return ord(c) - ord('a')
        if 'A' <= c <= 'Z':
            return ord(c.lower()) - ord('a')
        raise ValueError("Invalid vertex label: " + c)

    G = nx.Graph()
    G.add_nodes_from(range(n))

    for v, neighs in enumerate(neighbor_lists):
        for c in neighs:
            u = letter_to_index(c)
            if u != v:
                G.add_edge(v, u)

    return G


# ---------- Worker ----------

def check_graph(task):
    defect, n, line_no, line = task
    g = parse_line(line)
    if g is None:
        return defect, n, line_no, True  # comments/empty treated as feasible

    feasible, _ = is_mixed_defect_colorable_graph6(g, defect, verbose=False)
    return defect, n, line_no, feasible


# ---------- Batch generator with checkpoint ----------

def batched_task_generator(defects, ns, batch_size, progress):
    batch = []

    for defect in defects:
        for n in ns:
            filename = f"torus_triangulations_n{n}.txt"
            key = progress_key(defect, n)
            last_done = progress.get(key, -1)

            if not os.path.exists(filename):
                logger.warning("Missing file %s", filename)
                continue

            logger.info("Reading %s for defect %s (resume after line %d)",
                        filename, defect, last_done)

            with open(filename) as f:
                for line_no, line in enumerate(f):
                    if line_no <= last_done:
                        continue
                    stripped = line.strip()
                    if not stripped or stripped.startswith('#'):
                        continue

                    batch.append((defect, n, line_no, line))

                    if len(batch) >= batch_size:
                        yield batch
                        batch = []

    if batch:
        yield batch


# ---------- Main ----------

if __name__ == "__main__":
    # defects = [[0, 1, 1, 1], [0, 0, 1, 2], [0, 0, 0, 3]]
    defects = [[0, 0, 1, 2]]
    ns = range(7, 15)

    max_workers = 30
    batch_size = 30000

    # Load checkpoint
    progress = load_checkpoint()

    # Open infeasible cases file for append
    infeasible_fp = open(INFEASIBLE_FILE, "a", buffering=1)  # line-buffered

    with ProcessPoolExecutor(max_workers=max_workers) as executor:
        for batch_idx, batch in enumerate(batched_task_generator(defects, ns, batch_size, progress), start=1):
            logger.info("Processing batch %d (%d tasks)", batch_idx, len(batch))

            filename_cache = {}  # avoid re-opening files for each infeasible case

            for defect, n, line_no, feasible in executor.map(check_graph, batch):

                key = progress_key(defect, n)
                progress[key] = max(progress.get(key, -1), line_no)

                # If not feasible: save permanently
                if not feasible:
                    logger.info("Infeasible: defect=%s, n=%d, line=%d", defect, n, line_no)

                    # Read corresponding line from file
                    fname = f"torus_triangulations_n{n}.txt"
                    if fname not in filename_cache:
                        filename_cache[fname] = open(fname)

                    f = filename_cache[fname]
                    f.seek(0)
                    for ln, line in enumerate(f):
                        if ln == line_no:
                            break

                    record = {
                        "defect": defect,
                        "n": n,
                        "line_no": line_no,
                        "line": line.strip()
                    }
                    infeasible_fp.write(json.dumps(record) + "\n")
                    infeasible_fp.flush()

            save_checkpoint(progress)

    infeasible_fp.close()
    logger.info("Finished.")

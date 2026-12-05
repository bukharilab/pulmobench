"""
Load the graph from the CSVs in neo4j_db/import/, using Scripts_26.06/.

Replaces the 2024 workflow of pasting Scripts/*.txt into the Neo4j Browser one
at a time. Those scripts pulled their CSVs from Google Drive share links, which
is neither reproducible nor inspectable; these read the bind-mounted import
directory instead.

The important behaviour here is failure detection. apoc.periodic.iterate does
not raise -- it returns counts. A relationship loader whose MATCH finds nothing
reports batches: n, failedBatches: 0 and creates zero edges, silently. That is
how linkedDiseases.csv (61,648 rows) produced almost no TREATS edges in 2024.
So every statement is checked on two axes: failedBatches must be 0, AND the
relationship/node count must actually have moved.

    ./.venv/bin/python run_load.py            # load
    ./.venv/bin/python run_load.py --wipe     # delete everything first
"""
import os
import sys
import time

from neo4j import GraphDatabase

# Defaults to THIS project's instance (filtered new data, 37687) -- not the
# unfiltered sibling on 17687 or old data on 7687. Override with NEO4J_URI.
# This one WRITES, so pointing it at the wrong graph is destructive.
URI = os.environ.get("NEO4J_URI", "bolt://localhost:37687")
USER = os.environ.get("NEO4J_USER", "neo4j")
PWD = os.environ.get("NEO4J_PASSWORD", "password")
BASE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = os.path.join(BASE, "Scripts_26.06")


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def statements(path):
    """Split a .cypher file into statements.

    Semicolon-separated, with // comments stripped first. None of the loaders
    put a semicolon inside a string literal, so this stays simple on purpose.
    """
    with open(path) as fh:
        text = fh.read()
    lines = [ln for ln in text.splitlines() if not ln.strip().startswith("//")]
    return [s.strip() for s in "\n".join(lines).split(";") if s.strip()]


def counts(driver):
    recs, _, _ = driver.execute_query(
        "MATCH (n) WITH count(n) AS nodes "
        "CALL { MATCH ()-[r]->() RETURN count(r) AS rels } "
        "RETURN nodes, rels"
    )
    return recs[0]["nodes"], recs[0]["rels"]


def wipe(driver):
    log("wiping the graph")
    driver.execute_query(
        "CALL apoc.periodic.iterate('MATCH (n) RETURN n','DETACH DELETE n',"
        "{batchSize:10000}) YIELD batches, failedBatches RETURN batches, failedBatches"
    )
    for q in ("SHOW CONSTRAINTS YIELD name RETURN name",
              "SHOW INDEXES YIELD name, type WHERE type <> 'LOOKUP' RETURN name"):
        recs, _, _ = driver.execute_query(q)
        for r in recs:
            kind = "CONSTRAINT" if "CONSTRAINT" in q else "INDEX"
            driver.execute_query(f"DROP {kind} {r['name']} IF EXISTS")
    n, r = counts(driver)
    if n or r:
        sys.exit(f"wipe failed: {n} nodes / {r} relationships remain")
    log("graph empty")


def main():
    driver = GraphDatabase.driver(URI, auth=(USER, PWD))
    driver.verify_connectivity()
    log(f"connected, {URI}")

    fresh = "--wipe" in sys.argv
    if fresh:
        wipe(driver)

    files = sorted(f for f in os.listdir(SCRIPTS) if f.endswith(".cypher"))
    if not files:
        sys.exit(f"no .cypher files in {SCRIPTS}")

    failures = []
    for fname in files:
        path = os.path.join(SCRIPTS, fname)
        for i, stmt in enumerate(statements(path)):
            label = fname if i == 0 else f"{fname}[{i}]"
            before = counts(driver)
            t0 = time.time()

            if stmt.upper().startswith(("CREATE CONSTRAINT", "CREATE INDEX")):
                driver.execute_query(stmt)
                log(f"{label:<42} ok ({time.time()-t0:.1f}s)")
                continue

            recs, _, _ = driver.execute_query(
                stmt + " YIELD batches, total, timeTaken, committedOperations, "
                       "failedOperations, failedBatches, errorMessages "
                       "RETURN batches, total, committedOperations, "
                       "failedOperations, failedBatches, errorMessages"
            )
            r = recs[0]
            after = counts(driver)
            d_nodes, d_rels = after[0] - before[0], after[1] - before[1]

            log(f"{label:<42} total={r['total']:>9,} committed={r['committedOperations']:>9,} "
                f"+{d_nodes:,}n +{d_rels:,}r ({time.time()-t0:.1f}s)")

            if r["failedBatches"] or r["failedOperations"]:
                failures.append(
                    f"{label}: {r['failedBatches']} failed batches, "
                    f"{r['failedOperations']} failed operations -- {r['errorMessages']}")
            elif (fresh and r["total"] > 0 and d_nodes == 0 and d_rels == 0
                    and ("MERGE" in stmt.upper() or "CREATE" in stmt.upper())):
                # Only meaningful on a fresh load, and only for statements that
                # are supposed to add something. 20_scores.cypher just SETs a
                # property, and every loader is idempotent, so on a re-run over
                # an already-populated graph zero delta is the correct outcome.
                failures.append(
                    f"{label}: processed {r['total']:,} rows but changed nothing "
                    f"-- the MATCH almost certainly found no nodes")

    nodes, rels = counts(driver)
    print(f"\n=== graph: {nodes:,} nodes / {rels:,} relationships ===", flush=True)

    if failures:
        print("\n=== PROBLEMS ===", flush=True)
        for f in failures:
            print(f"  ! {f}", flush=True)
        driver.close()
        return 1

    log("load complete, no failures")
    driver.close()
    return 0


if __name__ == "__main__":
    sys.exit(main())

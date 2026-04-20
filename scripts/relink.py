import logging
import sys
import bw2data as bd
from bw2io.utils import DEFAULT_FIELDS, activity_hash

logging.basicConfig(format='%(message)s', level=logging.INFO, stream=sys.stdout)

def identify_relink_need(db: bd.Database, background: bd.Database):
    """
    Go through a foreground database 'db' and check whether it has connections to databases other than the specified 'background'.

    Returns a dictionary of the other connected databases with their respective number of connecting exchanges.
    """
    edges_to_relink = []
    other_bd_name   = {}

    for node in db:
        for edge in node.technosphere(): # technosphere() covers all functional flows used within the database, so is sufficient to find all connections to the background
            edge_db = edge["database"]
            if edge_db != db.name and edge_db != background.name: 
                edges_to_relink.append(edge)
                other_bd_name[edge["database"]] = other_bd_name.get(edge["database"], 0) + 1

    logging.info(f"{len(edges_to_relink)} exchanges not linked to desired background database.")

    if len(edges_to_relink) > 0: logging.info(f"Exchanges found to databases: {other_bd_name}")
 
    return other_bd_name

def relink_exchanges_existing_db(db: bd.Database, old: str, other: bd.Database) -> tuple:
    """
    Taken from 'strategies' in 'activity_browser.bwutils' and adapted to bw25. Note that in this adaptation, it no longer flags cases where duplicate keys occur.

    Relinks exchanges of 'db' from 'old' to 'other'. The relinking itself is done by a helper function. Also returns exchanges between 'db' and 'old' which could not be relinked.
    """
    candidates = {}

    for ds in other:
        key = activity_hash(ds, DEFAULT_FIELDS)
        candidates[key] = ds.key

    exchanges = [
        exc
        for act in db
        for exc in act.edges()
        if exc.get("type") in {"biosphere", "technosphere"} and exc["database"] == old
    ]
    
    (remainder, altered, unlinked_exchanges) = relink_exchanges(exchanges, candidates)

    logging.info(f"Relinked database '{db.name}', {altered} exchanges changed from '{old}' to '{other.name}'.")

    if remainder > 0: logging.info(f"Note: {remainder} exchanges could not be relinked.")

    return unlinked_exchanges

def relink_exchanges(exchanges: list, candidates: dict) -> tuple:
    """
    Taken from 'strategies' in 'activity_browser.bwutils' and adapted to bw25.

    Helper function for relink_exchanges_existing_db which matches the exchanges to be relinked across databases and then updates these exchanges accordingly.
    """
    altered = 0
    remainder = 0
    unlinked_exchanges = {}
    # only do relinking on external biosphere/technosphere exchanges.
    for exc in exchanges:
        # use the input activity to generate the hash.
        key = activity_hash(exc.input, DEFAULT_FIELDS)
        if key in candidates:
            exc["input"], exc["database"] = candidates[key], candidates[key][0]
            altered += 1
        else:
            remainder += 1
            unlinked_exchanges[exc.input] = key
        exc.save()

    return (remainder, altered, unlinked_exchanges)

def relink_pipeline(db, background):
    """
    Pipeline function to more cleanly the full relinking sequence.
    """
    olds = identify_relink_need(db, background)
    for old in olds:
        relink_exchanges_existing_db(db, old, background)
    db.process()
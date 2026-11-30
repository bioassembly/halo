"""Project HALO's published SQLite graph into an optional Neo4j database."""
from backend.app.core.store import DB
from backend.app.services.exporter import cypher_statements


def _statements():
    DB.seed()
    entities, relations = DB.graph()
    return list(cypher_statements(entities.values(), relations))


def build_cypher():
    return ";\n".join(_statements()) + ";"


def dry_run():
    statements = _statements()
    return {"statements": len(statements), "chars": sum(map(len, statements)), "status": "dry-run-ok"}


def load_live(uri, user, password):
    from neo4j import GraphDatabase
    statements = _statements()
    with GraphDatabase.driver(uri, auth=(user, password)) as driver, driver.session() as session:
        with session.begin_transaction() as tx:
            for statement in statements:
                tx.run(statement).consume()
            tx.commit()
    return {"status": "loaded", "statements": len(statements)}

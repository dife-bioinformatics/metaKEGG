"""Local browser interface for the metaKEGG pipelines."""

def main():
    from .server import main as serve

    serve()

"""Alternative trial radii after four rejected spherical code witnesses."""
from probes import ProcessPoolExecutor,probe
from extend_seeds import setup,probes

if __name__=="__main__":
    with ProcessPoolExecutor(2) as pool:
        jobs=[pool.submit(probe,t) for t in [(28,.50025,.007),(36,.50024,.008)]]
        setup()
        with ProcessPoolExecutor(2) as extra:
            list(extra.map(probes.probe,[(46,.50025,.011),(47,.50026,.011)]))
        for job in jobs:
            job.result()

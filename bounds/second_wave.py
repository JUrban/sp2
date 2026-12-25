"""One additional narrow cap in every remaining single-count dimension."""
from probes import probe, ProcessPoolExecutor
wave=[(13,.5005,.009),(14,.50051,.009),(15,.50052,.009),(17,.50049,.008),
      (19,.50046,.008),(20,.50042,.008),(21,.50049,.009),(22,.5005,.009),
      (23,.50034,.007),(25,.50035,.007),(27,.50046,.009),(28,.50033,.007),
      (29,.50044,.009),(30,.50043,.009),(32,.50052,.011),(35,.50026,.006),
      (38,.50041,.010),(39,.50038,.009),(41,.50019,.006)]
if __name__=="__main__":
    with ProcessPoolExecutor(5) as pool:
        list(pool.map(probe, wave))

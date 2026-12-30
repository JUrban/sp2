# Fresh replays of the five-count bound

The [reproduction commands](../README.md#reproduction) use verification
files from Git archives. These are internal checks on the development
machine.

* [Constants](constants.log), [local interval and separate integer
  implementations](local.log), [both radial arguments](radial.log).
  Standalone archive at 97add501, seven workers in the local checks.
  The two local runs use the SHA-256 digest given in the guide.
* [Through 4.002](2.log), [through 4.010](10.log), [through 4.040](40.log).
  All three checks with both reconstructions from the standalone archive
  at 0ebf67e5.
* The first standalone bundle lacked a Python helper for the mixed
  expansion. Commit b6c0cab3 added that dependency. The mixed replay
  uses the updated archive at 941f44d5.
  [All twenty mixed triples](grouped.log) passed with both expansions matching and no unresolved boxes.

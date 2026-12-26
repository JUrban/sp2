"""Reproduce the finite packet and four-pair arithmetic checks."""
from caps import verify as caps
from pos import verify as spectral
from packet import short_and_tail,vertical
import runpy
if __name__=="__main__":
 caps()
 spectral()
 runpy.run_module("saddle",run_name="__main__")
 short_and_tail()
 vertical()
 runpy.run_module("transfer",run_name="__main__")
 runpy.run_module("gain",run_name="__main__")

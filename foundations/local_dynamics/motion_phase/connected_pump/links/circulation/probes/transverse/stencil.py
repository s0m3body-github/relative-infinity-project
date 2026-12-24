"""Check the stencil prescription with an independent trial momentum."""
from . import pilot, model, study, test_protocol
import unittest
from rip_queue.science import evidence, verdict

if __name__=="__main__":
    pilot.checks()
    if not unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromModule(test_protocol)).wasSuccessful():
        raise AssertionError("protocol")
    evidence("stencil",{name:model.evolve(24,16,.91,-1.23,"full",30.,30.,5.,2,1024,.24,1,47.5,
                                          "matched",radius)
                        for name,radius in (("twelve",6),("nearest",1))})
    verdict("diagnostic")

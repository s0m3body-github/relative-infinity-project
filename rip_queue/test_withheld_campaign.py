import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from . import catalog
from .submit_withheld_wave import Campaign, FIT
from .test_queue import PLAN


class CampaignRecovery(unittest.TestCase):
    def test_deadline_and_repeated_maintenance_preserve_jobs_and_scores(self):
        rev = "abc"
        fields = {k:dict(choices=v) for k,v in dict(panel=["joint"],group=["core"],
                  family=["singlet-p","all"],law=["constant"],cap=["8"]).items()}
        def plan(recipe,revision,parameters):
            return dict(PLAN,recipe=recipe,revision=revision,parameters=parameters)

        with TemporaryDirectory() as tmp, patch.object(catalog,"STATE",Path(tmp)), \
                patch.object(catalog,"recipes",return_value={FIT:{"parameters":fields}}), \
                patch.object(catalog,"plan",side_effect=plan), patch.object(catalog,"revision",return_value=rev):
            campaign = Campaign(rev)
            campaign.submit(0,2,False)
            folder = Path(tmp)/"checkpoint"
            # Limit the test to four waves. The singlet controls close at three.
            with patch.dict("rip_queue.submit_withheld_wave.MAX_SHARDS", {"singlet-p":3,"all":4},clear=True):
                campaign.maintain(4000000000,folder)
                campaign.maintain(4000000000,folder)
                self.assertEqual(len(campaign.db.list()),9)
                self.assertEqual(len(json.loads((folder/"summaries.json").read_bytes())),2)
                for job in campaign.db.list():
                    if job["plan"]["recipe"]==FIT+"-score":
                        self.assertEqual(len(job["plan"]["after"]),job["plan"]["parameters"]["count"])
                saved=json.loads((folder/"state.json").read_bytes())
                # Model a restart just before the deadline, after the last wave was saved.
                (folder/"state.json").write_text(json.dumps(dict(saved,end=1,finished=False)))
                campaign.maintain(1,folder)
                self.assertTrue(json.loads((folder/"state.json").read_bytes())["finished"])
                self.assertEqual(len(campaign.db.list()),9)

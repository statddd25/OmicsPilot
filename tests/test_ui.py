from pathlib import Path
import unittest
from streamlit.testing.v1 import AppTest


class WebTest(unittest.TestCase):
    def test_end_to_end(self):
        app = AppTest.from_file(str(Path("app.py").resolve()), default_timeout=300).run()
        self.assertFalse(app.exception)
        next(b for b in app.button if "运行分析" in b.label).click().run()
        self.assertFalse(app.exception)
        self.assertFalse(app.error)
        self.assertEqual([a.value for a in app.metric], ["20", "9", "20"])
        self.assertTrue(
            {"ora", "gsea", "immune", "G", "M", "links"} <= app.session_state["result"][1][1].keys()
        )
        next(b for b in app.radio if b.label == "查看组学").set_value("M").run()
        self.assertFalse(app.exception)
        app.selectbox[1].select(0.01).run()
        self.assertFalse(app.metric)

    def test_public_demo(self):
        from unittest.mock import patch

        with patch.dict("os.environ", {"OMICS_DEMO_ONLY": "1"}):
            app = AppTest.from_file(str(Path("app.py").resolve())).run(timeout=30)
            self.assertFalse(app.exception)
            self.assertFalse(app.get("file_uploader"))
            self.assertFalse(any("上传数据" in r.options for r in app.radio))
            self.assertEqual(len(app.get("vega_lite_chart")), 2)

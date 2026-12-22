"""Unit tests for saving images of zero-length predicted proteins."""

import tempfile
import unittest
from types import SimpleNamespace
from unittest import mock

from agfusion import model


class TestZeroLengthProteinPlot(unittest.TestCase):
    """Test save_images skips empty fusion proteins and keeps exon plots."""

    def _make_fusion(self, protein_length):
        transcript = SimpleNamespace(
            has_coding_potential=True,
            protein_length=protein_length,
        )
        fusion = model.Fusion.__new__(model.Fusion)
        fusion.transcripts = {"ENST00000000001_ENST00000000002": transcript}
        return fusion

    def test_zero_length_protein_plot_is_skipped(self):
        """A zero-length predicted protein still gets its exon diagram."""
        fusion = self._make_fusion(0)
        with (
            tempfile.TemporaryDirectory() as out_dir,
            mock.patch.object(model.plot, "PlotFusionProtein") as protein_plot,
            mock.patch.object(model.plot, "PlotFusionExons") as exon_plot,
        ):
            fusion.save_images(out_dir=out_dir, plot_wt=False)

            protein_plot.assert_not_called()
            exon_plot.assert_called_once()
            exon_plot.return_value.draw.assert_called_once()
            exon_plot.return_value.save.assert_called_once()

    def test_nonzero_length_protein_plot_is_kept(self):
        """A normal predicted protein is still plotted alongside its exons."""
        fusion = self._make_fusion(42)
        with (
            tempfile.TemporaryDirectory() as out_dir,
            mock.patch.object(model.plot, "PlotFusionProtein") as protein_plot,
            mock.patch.object(model.plot, "PlotFusionExons") as exon_plot,
        ):
            fusion.save_images(out_dir=out_dir, plot_wt=False)

            protein_plot.assert_called_once()
            protein_plot.return_value.draw.assert_called_once()
            protein_plot.return_value.save.assert_called_once()
            exon_plot.assert_called_once()

# This file is part of ip_isr.
#
# Developed for the LSST Data Management System.
# This product includes software developed by the LSST Project
# (https://www.lsst.org).
# See the COPYRIGHT file at the top-level directory of this distribution
# for details of code ownership.
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.
import os
import tempfile
import unittest

import numpy as np

import lsst.utils.tests
from lsst.ip.isr import ElectrostaticBrighterFatterDistortionMatrix


class ElectrostaticBrighterFatterTestCase(lsst.utils.tests.TestCase):
    """Tests for the calibration of the electrostatic brighter-fatter
    correction.
    """

    def makeCalib(self, fitRange, filters=()):
        """Make a calibration with different random values in all arrays.

        Parameters
        ----------
        fitRange : `int`
            Size of the arrays of the model.
        filters : `~collections.abc.Iterable` [`str`], optional
            Names of the filters with arrays of their own.

        Returns
        -------
        calib : `lsst.ip.isr.ElectrostaticBrighterFatterDistortionMatrix`
            The calibration.
        """
        rng = np.random.default_rng(6)
        calib = ElectrostaticBrighterFatterDistortionMatrix(
            inputRange=10, fitRange=fitRange, availableFilters=list(filters)
        )
        calib.ampNames = ["C00", "C01"]
        calib.gain = {"C00": 1.5, "C01": 1.6}
        calib.fitParamNames = ["zq", "a"]
        calib.freeFitParamNames = ["zq", "a"]
        calib.fitParams = {"zq": 1.0, "a": 2.0}
        calib.fitParamErrors = {"zq": 0.1, "a": 0.2}
        calib.fitParamCovMatrix = np.eye(2)
        calib.fitChi2 = 1.0
        calib.fitReducedChi2 = 1.0
        for name in ("aMatrix", "aMatrixSigma"):
            setattr(calib, name, rng.normal(size=(10, 10)))
        for name in ("aMatrixModel", "ath", "athMinusBeta", "aN", "aS", "aE", "aW"):
            setattr(calib, name, rng.normal(size=(fitRange, fitRange)))
            setattr(calib, f"{name}ByFilter", {f: rng.normal(size=(fitRange, fitRange)) for f in filters})
        calib.updateMetadata(DETECTOR=0)
        return calib

    def testIO(self):
        """Test that files of all formats give the same calibration back."""
        for fitRange in (10, 8):
            for filters in ((), ("g_6", "i_39")):
                calib = self.makeCalib(fitRange, filters)
                for extension in (".yaml", ".ecsv", ".fits"):
                    with (
                        self.subTest(fitRange=fitRange, filters=filters, extension=extension),
                        tempfile.TemporaryDirectory() as directory,
                        self.assertNoLogs(level="WARNING"),
                    ):
                        path = os.path.join(directory, "calib" + extension)
                        if extension == ".fits":
                            result = type(calib).readFits(calib.writeFits(path))
                        else:
                            result = type(calib).readText(calib.writeText(path))
                        for name in ("aMatrix", "aMatrixSigma", "aMatrixModel", "ath", "athMinusBeta",
                                     "aN", "aS", "aE", "aW"):
                            np.testing.assert_allclose(getattr(result, name), getattr(calib, name),
                                                       rtol=1e-12, err_msg=name)
                        self.assertEqual(list(result.availableFilters), list(filters))
                        for name in ("aMatrixModel", "ath", "athMinusBeta", "aN", "aS", "aE", "aW"):
                            arrays = getattr(result, f"{name}ByFilter")
                            self.assertEqual(list(arrays), list(filters))
                            for f in filters:
                                np.testing.assert_allclose(arrays[f], getattr(calib, f"{name}ByFilter")[f],
                                                           rtol=1e-12, err_msg=name)


class MemoryTester(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()

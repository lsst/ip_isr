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
import unittest

import numpy as np

import lsst.utils.tests

from lsst.afw.cameraGeom import ReadoutCorner
from lsst.ip.isr.isrMock import RawMock
from lsst.ip.isr.isrMockLSST import IsrMockLSST
from lsst.ip.isr import IsrStatisticsTask, IsrStatisticsTaskConfig, IsrTask


class IsrStatisticsTestCase(lsst.utils.tests.TestCase):
    def setUp(self):
        config = IsrTask.ConfigClass()
        config.doAssembleCcd = True
        config.doOverscan = True
        config.overscan.fitType = 'MEDIAN_PER_ROW'
        config.doBias = False
        config.doDark = False
        config.doFlat = False
        config.doLinearize = False
        config.doCalculateStatistics = True
        config.doFringe = False
        config.isrStats.doBandingStatistics = True

        self.task = IsrTask(config=config)
        self.exposure = RawMock().run()

        self.overscans = []
        for amp in self.exposure.getDetector().getAmplifiers():
            overscanResults = self.task.overscanCorrection(self.exposure, amp)
            self.overscans.append(overscanResults)

    def test_bandingStatistics(self):
        """Look at the banding on a raw mock image.

        The value obtained is far larger than we expect in real data.
        """
        bandingResults = self.task.isrStats.measureBanding(self.exposure, self.overscans)

        self.assertFloatsAlmostEqual(bandingResults['DET_BANDING'], 153.6335, atol=1e2)

    def test_ctiOverscans(self):
        """Test that the CTI statistics use the serial and the parallel
        overscan, in the order in which the pixels are read.
        """
        mock = IsrMockLSST()
        # The clipped mean needs values that are not all the same.
        # The levels are too high for the overload of makeStatistics for
        # 16-bit integers, which would drop the fractions of a float32 array.
        rng = np.random.default_rng(201)
        serialLevel, parallelLevel = 1e5, 2e5
        untrimmed = mock.getExposure(isTrimmed=False)
        trimmed = mock.getExposure(isTrimmed=True)
        for exposure in (untrimmed, trimmed):
            exposure.image.array[:, :] = rng.normal(0.0, 0.05, exposure.image.array.shape)
            exposure.metadata["LSST ISR UNITS"] = "electron"
        detector = untrimmed.getDetector()
        for amp in detector:
            trimmed.metadata[f"LSST ISR PTCTURNOFF {amp.getName()}"] = 1e5
            corner = amp.getReadoutCorner()
            serial = untrimmed.image[amp.getRawSerialOverscanBBox()].array
            columns = np.arange(serial.shape[1])
            if corner in (ReadoutCorner.LR, ReadoutCorner.UR):
                columns = columns[::-1]
            serial[:, :] += serialLevel + columns[np.newaxis, :]
            parallel = untrimmed.image[amp.getRawParallelOverscanBBox()].array
            rows = np.arange(parallel.shape[0])
            if corner in (ReadoutCorner.UL, ReadoutCorner.UR):
                rows = rows[::-1]
            parallel[:, :] += parallelLevel + rows[:, np.newaxis]

        config = IsrStatisticsTaskConfig()
        config.doCtiStatistics = True
        gains = {amp.getName(): 1.0 for amp in detector}
        results = IsrStatisticsTask(config=config).measureCti(trimmed, untrimmed, gains)
        for amp in detector:
            stats = results[amp.getName()]
            nColumns = amp.getRawSerialOverscanBBox().getWidth()
            nRows = amp.getRawParallelOverscanBBox().getHeight()
            np.testing.assert_allclose(stats["SERIAL_OVERSCAN_VALUES"], serialLevel + np.arange(nColumns),
                                       rtol=0, atol=0.1)
            np.testing.assert_allclose(stats["PARALLEL_OVERSCAN_VALUES"], parallelLevel + np.arange(nRows),
                                       rtol=0, atol=0.1)


class MemoryTester(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    import sys
    setup_module(sys.modules[__name__])
    unittest.main()

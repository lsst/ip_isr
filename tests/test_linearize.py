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

import logging
import numpy as np

import lsst.utils.tests
import lsst.utils
import lsst.afw.image as afwImage
import lsst.afw.math as afwMath
import lsst.afw.cameraGeom as cameraGeom
from lsst.afw.geom.testUtils import BoxGrid
from lsst.afw.image.testUtils import makeRampImage
from lsst.ip.isr import applyLookupTable, Linearizer
from lsst.ip.isr.linearize import SplineLUT, LinearizeSpline, LinearizeDoubleSpline
from scipy.interpolate import Akima1DInterpolator


def referenceImage(image, detector, linearityType, inputData, table=None):
    """Generate a reference linearization.

    Parameters
    ----------
    image: `lsst.afw.image.Image`
        Image to linearize.
    detector: `lsst.afw.cameraGeom.Detector`
        Detector this image is from.
    linearityType: `str`
        Type of linearity to apply.
    inputData: `numpy.array`
        An array of values for the linearity correction.
    table: `numpy.array`, optional
        An optional lookup table to use.

    Returns
    -------
    outImage: `lsst.afw.image.Image`
        The output linearized image.
    numOutOfRange: `int`
        The number of values that could not be linearized.

    Raises
    ------
    RuntimeError :
        Raised if an invalid linearityType is supplied.
    """
    numOutOfRange = 0
    for ampIdx, amp in enumerate(detector.getAmplifiers()):
        ampIdx = (ampIdx // 3, ampIdx % 3)
        bbox = amp.getBBox()
        imageView = image.Factory(image, bbox)

        if linearityType == 'Squared':
            sqCoeff = inputData[ampIdx]
            array = imageView.getArray()

            array[:] = array + sqCoeff*array**2
        elif linearityType == 'LookupTable':
            rowInd, colIndOffset = inputData[ampIdx]
            rowInd = int(rowInd)
            tableRow = table[rowInd, :]
            numOutOfRange += applyLookupTable(imageView, tableRow, colIndOffset)
        elif linearityType == 'Polynomial':
            coeffs = inputData[ampIdx]
            array = imageView.getArray()
            summation = np.zeros_like(array)
            for index, coeff in enumerate(coeffs):
                summation += coeff*np.power(array, (index + 2))
            array += summation
        elif linearityType == 'Spline':
            centers, values = np.split(inputData, 2)  # This uses the full data
            # Note that we are using the slow afw AKIMA_SPLINE interpolator
            # to offset the data, but using the equivalent but faster scipy
            # Akima1DInterpolator to correct the data.
            interp = afwMath.makeInterpolate(centers.tolist(), values.tolist(),
                                             afwMath.stringToInterpStyle('AKIMA_SPLINE'))
            array = imageView.getArray()
            delta = interp.interpolate(array.flatten())
            array -= np.array(delta).reshape(array.shape)
        elif linearityType == 'DoubleSpline':
            nNodes1 = int(inputData[0])
            nNodes2 = int(inputData[1])

            centers1, values1 = np.split(inputData[2: 2 + 2*nNodes1], 2)
            centers2, values2 = np.split(inputData[2 + 2*nNodes1: 2 + 2*nNodes1 + 2*nNodes2], 2)
            interp1 = afwMath.makeInterpolate(centers1.tolist(), values1.tolist(),
                                              afwMath.stringToInterpStyle('AKIMA_SPLINE'))
            interp2 = afwMath.makeInterpolate(centers2.tolist(), values2.tolist(),
                                              afwMath.stringToInterpStyle('AKIMA_SPLINE'))
            array = imageView.getArray()
            delta1 = interp1.interpolate(array.ravel())
            array -= np.asarray(delta1).reshape(array.shape)
            delta2 = interp2.interpolate(array.ravel())
            array -= np.asarray(delta2).reshape(array.shape)
        else:
            raise RuntimeError(f"Unknown linearity: {linearityType}")
    return image, numOutOfRange


class LinearizeTestCase(lsst.utils.tests.TestCase):
    """Unit tests for linearizers.
    """

    def setUp(self):
        # This uses the same arbitrary values used in previous tests.
        self.bbox = lsst.geom.Box2I(lsst.geom.Point2I(-31, 22), lsst.geom.Extent2I(100, 85))
        self.ampArrangement = (2, 3)
        self.numAmps = self.ampArrangement[0]*self.ampArrangement[1]

        # Squared Parameters
        self.sqCoeffs = np.array([[0, 5e-6, 2.5e-5], [1e-5, 1.1e-6, 2.1e-6]], dtype=float)

        # Lookup Table Parameters
        self.colIndOffsets = np.array([[0, -50, 2.5], [37, 1, -3]], dtype=float)
        self.rowInds = np.array([[0, 1, 4], [3, 5, 2]])
        # This creates a 2x3 array (matching the amplifiers) that contains a
        # 2x1 array containing [colIndOffset_i, rowInd_i].
        self.lookupIndices = np.transpose(np.stack((self.rowInds, self.colIndOffsets), axis=0),
                                          axes=[1, 2, 0])

        rng = np.random.Generator(np.random.MT19937(1))
        self.table = rng.normal(scale=55, size=(self.numAmps, 2500))
        self.assertLess(np.max(self.rowInds), self.numAmps, "error in test conditions; invalid row index")

        # Polynomial Parameters: small perturbation on Squared
        self.polyCoeffs = np.array([[[0, 1e-7], [5e-6, 1e-7], [2.5e-5, 1e-7]],
                                    [[1e-5, 1e-7], [1.1e-6, 1e-7], [2.1e-6, 1e-7]]], dtype=float)

        # Spline coefficients: should match a 1e-6 Squared solution
        self.splineCoeffs = np.array([0.0, 1000, 2000, 3000, 4000, 5000,
                                      0.0, 1.0, 4.0, 9.0, 16.0, 25.0])

        # Double spline coefficients.
        self.doubleSplineCoeffs = np.asarray(
            [
                5,  # Number of nodes in first spline.
                6,  # Number of nodes in second spline.
                0.0, 2000., 3000., 4000., 5000.,  # Nodes for first spline.
                0.0, 0.01, 0.02, 0.03, 0.04,  # Values for first spline.
                0.0, 1000, 2000, 3000, 4000, 5000,  # Nodes for second spline.
                0.0, 1.0, 4.0, 9.0, 16.0, 25.0,  # Values for second spline.
                0.0, 0.0,  # Extra filler.
            ],
        )

        self.log = logging.getLogger("lsst.ip.isr.testLinearizer")

    def tearDown(self):
        # destroy LSST objects so memory test passes.
        self.bbox = None
        self.detector = None

    def compareResults(self, linearizedImage, linearizedOutOfRange, linearizedCount, linearizedAmps,
                       referenceImage, referenceOutOfRange, referenceCount, referenceAmps):
        """Run assert tests on results.

        Parameters
        ----------
        linearizedImage : `lsst.afw.image.Image`
            Corrected image.
        linearizedOutOfRange : `int`
            Number of measured out-of-range pixels.
        linearizedCount : `int`
            Number of amplifiers that should be linearized.
        linearizedAmps : `int`
            Total number of amplifiers checked.
        referenceImage : `lsst.afw.image.Image`
            Truth image to compare against.
        referenceOutOfRange : `int`
            Number of expected out-of-range-pixels.
        referenceCount : `int`
            Number of amplifiers that are expected to be linearized.
        referenceAmps : `int`
            Expected number of amplifiers checked.
        """
        self.assertImagesAlmostEqual(linearizedImage, referenceImage)
        self.assertEqual(linearizedOutOfRange, referenceOutOfRange)
        self.assertEqual(linearizedCount, referenceCount)
        self.assertEqual(linearizedAmps, referenceAmps)

    def testBasics(self):
        """Test basic linearization functionality.
        """
        for imageClass in (afwImage.ImageF, afwImage.ImageD):
            inImage = makeRampImage(bbox=self.bbox, start=-5, stop=2500, imageClass=imageClass)

            for linearityType in ('Squared', 'LookupTable', 'Polynomial', 'Spline', 'DoubleSpline'):
                detector = self.makeDetector(linearityType)
                table = None
                inputData = {'Squared': self.sqCoeffs,
                             'LookupTable': self.lookupIndices,
                             'Polynomial': self.polyCoeffs,
                             'Spline': self.splineCoeffs,
                             'DoubleSpline': self.doubleSplineCoeffs}[linearityType]
                if linearityType == 'LookupTable':
                    table = np.array(self.table, dtype=inImage.getArray().dtype)
                linearizer = Linearizer(detector=detector, table=table)

                measImage = inImage.Factory(inImage, True)
                result = linearizer.applyLinearity(measImage, detector=detector, log=self.log)
                refImage, refNumOutOfRange = referenceImage(inImage.Factory(inImage, True),
                                                            detector, linearityType, inputData, table)

                # This is necessary for the same tests to be used on
                # all types.  The first amplifier has 0.0 for the
                # coefficient, which should be tested (it has a log
                # message), but we are not linearizing an amplifier
                # with no correction, so it fails the test that
                # numLinearized == numAmps.
                zeroLinearity = 1 if linearityType == 'Squared' else 0

                self.compareResults(measImage, result.numOutOfRange, result.numLinearized, result.numAmps,
                                    refImage, refNumOutOfRange, self.numAmps - zeroLinearity, self.numAmps)

                # Test a stand alone linearizer.  This ignores validate checks.
                measImage = inImage.Factory(inImage, True)
                storedLinearizer = self.makeLinearizer(linearityType)
                storedResult = storedLinearizer.applyLinearity(measImage, log=self.log)

                self.compareResults(measImage, storedResult.numOutOfRange, storedResult.numLinearized,
                                    storedResult.numAmps,
                                    refImage, refNumOutOfRange, self.numAmps - zeroLinearity, self.numAmps)

                # "Save to yaml" and test again
                storedDict = storedLinearizer.toDict()
                storedLinearizer = Linearizer().fromDict(storedDict)

                measImage = inImage.Factory(inImage, True)
                storedResult = storedLinearizer.applyLinearity(measImage, log=self.log)

                self.compareResults(measImage, storedResult.numOutOfRange, storedResult.numLinearized,
                                    storedResult.numAmps,
                                    refImage, refNumOutOfRange, self.numAmps - zeroLinearity, self.numAmps)

                # "Save to fits" and test again
                storedTable = storedLinearizer.toTable()
                storedLinearizer = Linearizer().fromTable(storedTable)

                measImage = inImage.Factory(inImage, True)
                storedResult = storedLinearizer.applyLinearity(measImage, log=self.log)

                self.compareResults(measImage, storedResult.numOutOfRange, storedResult.numLinearized,
                                    storedResult.numAmps,
                                    refImage, refNumOutOfRange, self.numAmps - zeroLinearity, self.numAmps)

                # Use a gain and test again
                measImage = inImage.Factory(inImage, True)
                storedLinearizer = self.makeLinearizer(linearityType)
                gains = {key: 1.0 for key in storedLinearizer.linearityType.keys()}
                storedResult = storedLinearizer.applyLinearity(measImage, log=self.log, gains=gains)

                self.compareResults(measImage, storedResult.numOutOfRange, storedResult.numLinearized,
                                    storedResult.numAmps,
                                    refImage, refNumOutOfRange, self.numAmps - zeroLinearity, self.numAmps)

    def makeDetector(self, linearityType, bbox=None):
        """Generate a fake detector for the test.

        Parameters
        ----------
        linearityType : `str`
            Which linearity to assign to the detector's cameraGeom.
        bbox : `lsst.geom.Box2I`, optional
            Bounding box to use for the detector.

        Returns
        -------
        detBuilder : `lsst.afw.cameraGeom.Detector`
            The fake detector.
        """
        bbox = bbox if bbox is not None else self.bbox
        numAmps = self.ampArrangement

        detName = "det_a"
        detId = 1
        detSerial = "123"
        orientation = cameraGeom.Orientation()
        pixelSize = lsst.geom.Extent2D(1, 1)

        camBuilder = cameraGeom.Camera.Builder("fakeCam")
        detBuilder = camBuilder.add(detName, detId)
        detBuilder.setSerial(detSerial)
        detBuilder.setBBox(bbox)
        detBuilder.setOrientation(orientation)
        detBuilder.setPixelSize(pixelSize)

        boxArr = BoxGrid(box=bbox, numColRow=numAmps)
        for i in range(numAmps[0]):
            for j in range(numAmps[1]):
                ampInfo = cameraGeom.Amplifier.Builder()
                ampInfo.setName("amp %d_%d" % (i + 1, j + 1))
                ampInfo.setBBox(boxArr[i, j])
                ampInfo.setLinearityType(linearityType)
                if linearityType == 'Squared':
                    ampInfo.setLinearityCoeffs([self.sqCoeffs[i, j]])
                elif linearityType == 'LookupTable':
                    # setLinearityCoeffs is picky about getting a mixed
                    # int/float list.
                    ampInfo.setLinearityCoeffs(np.array([self.rowInds[i, j], self.colIndOffsets[i, j],
                                                         0, 0], dtype=float))
                elif linearityType == 'Polynomial':
                    ampInfo.setLinearityCoeffs(self.polyCoeffs[i, j])
                elif linearityType == 'Spline':
                    ampInfo.setLinearityCoeffs(self.splineCoeffs)
                elif linearityType == 'DoubleSpline':
                    ampInfo.setLinearityCoeffs(self.doubleSplineCoeffs)
                detBuilder.append(ampInfo)

        return detBuilder

    def makeLinearizer(self, linearityType, bbox=None):
        """Construct a linearizer with the test coefficients.

        Parameters
        ----------
        linearityType : `str`
            Type of linearity to use.  The coefficients are set by the
            setUp method.
        bbox : `lsst.geom.Box2I`
            Bounding box for the full detector.  Used to assign
            amp-based bounding boxes.

        Returns
        -------
        linearizer : `lsst.ip.isr.Linearizer`
            A fully constructed, persistable linearizer.
        """
        bbox = bbox if bbox is not None else self.bbox
        numAmps = self.ampArrangement
        boxArr = BoxGrid(box=bbox, numColRow=numAmps)
        linearizer = Linearizer()
        linearizer.hasLinearity = True

        for i in range(numAmps[0]):
            for j in range(numAmps[1]):
                ampName = f"amp {i+1}_{j+1}"
                ampBox = boxArr[i, j]
                linearizer.ampNames.append(ampName)

                if linearityType == 'Squared':
                    linearizer.linearityCoeffs[ampName] = np.array([self.sqCoeffs[i, j]])
                elif linearityType == 'LookupTable':
                    linearizer.linearityCoeffs[ampName] = np.array(self.lookupIndices[i, j])
                    linearizer.tableData = self.table
                elif linearityType == 'Polynomial':
                    linearizer.linearityCoeffs[ampName] = np.array(self.polyCoeffs[i, j])
                elif linearityType == 'Spline':
                    linearizer.linearityCoeffs[ampName] = np.array(self.splineCoeffs)
                elif linearityType == 'DoubleSpline':
                    linearizer.linearityCoeffs[ampName] = np.asarray(self.doubleSplineCoeffs)

                linearizer.inputGain[ampName] = 1.0
                linearizer.inputTurnoff[ampName] = 100_000.0
                linearizer.linearityType[ampName] = linearityType
                linearizer.linearityBBox[ampName] = ampBox
                linearizer.inputAbscissa[ampName] = np.array([])
                linearizer.inputOrdinate[ampName] = np.array([])
                linearizer.inputMask[ampName] = np.array([], dtype=np.bool_)
                linearizer.inputGroupingIndex[ampName] = np.array([], dtype=np.int64)
                linearizer.inputNormalization[ampName] = np.array([])
                linearizer.fitParams[ampName] = np.array([])
                linearizer.fitParamsErr[ampName] = np.array([])
                linearizer.fitChiSq[ampName] = np.nan
                linearizer.fitResiduals[ampName] = np.array([])
                linearizer.fitResidualsSigmaMad[ampName] = np.nan
                linearizer.fitResidualsUnmasked[ampName] = np.array([])
                linearizer.fitResidualsModel[ampName] = np.array([])
                linearizer.linearFit[ampName] = np.array([])
                linearizer.linearityTurnoff[ampName] = np.nan
                linearizer.linearityMaxSignal[ampName] = np.nan

        return linearizer


class LinearizeSplineLUTTestCase(lsst.utils.tests.TestCase):
    """Test spline LUT approximation."""

    def setUp(self):
        self.coeffs = np.array(
            [
                3.10000000e+01, 4.20000000e+01, 0.00000000e+00, 1.00000000e+02,
                9.16666667e+02, 1.73333333e+03, 2.55000000e+03, 3.36666667e+03,
                4.18333333e+03, 5.00000000e+03, 1.00824468e+04, 1.51648935e+04,
                2.02473403e+04, 2.53297870e+04, 3.04122338e+04, 3.54946805e+04,
                4.05771273e+04, 4.56595740e+04, 5.07420208e+04, 5.58244675e+04,
                6.09069143e+04, 6.59893610e+04, 7.10718078e+04, 7.61542545e+04,
                8.12367013e+04, 8.63191480e+04, 9.14015948e+04, 9.64840415e+04,
                1.01566488e+05, 1.06648935e+05, 1.11731382e+05, 1.16813829e+05,
                1.21896275e+05, 0.00000000e+00, 2.57127737e-01, 9.18656313e-01,
                1.44500841e+00, 2.10392802e+00, 2.52352228e+00, 3.02482109e+00,
                3.39951782e+00, 5.73139402e+00, 7.80053896e+00, 9.49879550e+00,
                1.05805421e+01, 1.18831413e+01, 1.28236340e+01, 1.38840371e+01,
                1.51085197e+01, 1.76883772e+01, 2.05294873e+01, 2.05866913e+01,
                1.74193547e+01, 9.99885598e+00, 3.54508405e+00, -2.51815128e+00,
                -7.95380422e+00, -1.27917663e+01, -1.77831451e+01, -2.24518191e+01,
                -2.70152662e+01, -3.15776911e+01, -3.50369171e+01, -3.86511063e+01,
                0.00000000e+00, 3.01314367e+03, 6.02628734e+03, 9.03943102e+03,
                1.20525747e+04, 1.50657184e+04, 1.80788620e+04, 2.10920057e+04,
                2.41051494e+04, 2.71182930e+04, 3.01314367e+04, 3.31445804e+04,
                3.61577241e+04, 3.91708677e+04, 4.21840114e+04, 4.51971551e+04,
                4.82102988e+04, 5.12234424e+04, 5.42365861e+04, 5.72497298e+04,
                6.02628734e+04, 6.32760171e+04, 6.62891608e+04, 6.93023045e+04,
                7.23154481e+04, 7.53285918e+04, 7.83417355e+04, 8.13548791e+04,
                8.43680228e+04, 8.73811665e+04, 9.03943102e+04, 9.34074538e+04,
                9.64205975e+04, 9.94337412e+04, 1.02446885e+05, 1.05460029e+05,
                1.08473172e+05, 1.11486316e+05, 1.14499460e+05, 1.17512603e+05,
                1.20525747e+05, 1.23538891e+05, 0.00000000e+00, 5.56955070e+00,
                9.10051783e+00, 1.15758850e+01, 1.29073863e+01, 1.09894808e+01,
                6.77995949e+00, 2.49618378e+00, 6.22587525e+00, 9.58451741e+00,
                1.80369319e+01, 2.77149612e+01, 3.20840316e+01, 3.30687975e+01,
                3.46292108e+01, 3.90328292e+01, 3.98838232e+01, 3.58625699e+01,
                3.21882871e+01, 2.30733220e+01, 9.62716370e+00, -8.01735826e+00,
                -3.31899466e+01, -5.64462894e+01, -7.75822153e+01, -1.00876039e+02,
                -1.14279103e+02, -1.20797135e+02, -1.00824177e+02, -7.05961405e+01,
                -4.08397896e+01, -2.45405003e+01, -3.13275501e+01, -2.53090688e+01,
                -2.77171609e+01, -1.64968546e+01, 3.09687948e+02, -1.67409893e+02,
                2.47173203e+02, -1.89592184e+01, 1.66227471e+01, 9.69744458e+01,
                0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00,
                0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00,
                0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00,
                0.00000000e+00, 0.00000000e+00,
            ],
        )

    def test_splineLUT_single(self):
        nNodes1 = int(self.coeffs[0])
        coeff1 = self.coeffs[2: 2 + 2*nNodes1]
        centers1, values1 = np.split(coeff1, 2)

        lut = SplineLUT(centers1, values1)

        arr = np.linspace(1, centers1[-1], 20000, dtype=np.float32)

        # Old direct method
        interp = Akima1DInterpolator(centers1, values1, method="akima")
        lin_arr1 = arr.copy()
        lin_arr1 -= interp(np.clip(lin_arr1, centers1[0], centers1[-1] - 0.1))

        # New LUT method
        lin_arr2 = arr.copy()
        lut(lin_arr2)

        delta = lin_arr2 - lin_arr1
        frac_diff = (lin_arr2 - lin_arr1) / lin_arr1

        # The largest fractional deviations are at very low flux level.
        self.assertLess(np.max(np.abs(frac_diff)), 2e-4)
        # The largest deviations are at high flux.
        self.assertLess(np.max(np.abs(delta)), 1e-2)

    def test_splineLUT_double(self):
        nNodes1 = int(self.coeffs[0])
        nNodes2 = int(self.coeffs[1])
        coeff1 = self.coeffs[2: 2 + 2*nNodes1]
        centers1, values1 = np.split(coeff1, 2)
        coeff2 = self.coeffs[2 + 2*nNodes1: 2 + 2*nNodes1 + 2*nNodes2]
        centers2, values2 = np.split(coeff2, 2)

        lut = SplineLUT(centers1, values1, centers2=centers2, values2=values2)

        arr = np.linspace(1, centers1[-1], 20000, dtype=np.float32)

        # Old direct method
        interp1 = Akima1DInterpolator(centers1, values1, method="akima")
        interp2 = Akima1DInterpolator(centers2, values2, method="akima")
        lin_arr1 = arr.copy()
        lin_arr1 -= interp1(np.clip(lin_arr1, centers1[0], centers1[-1] - 0.1))
        lin_arr1 -= interp2(np.clip(lin_arr1, centers2[0], centers2[-1] - 0.1))

        # New LUT method
        lin_arr2 = arr.copy()
        lut(lin_arr2)

        delta = lin_arr2 - lin_arr1
        frac_diff = (lin_arr2 - lin_arr1) / lin_arr1

        # The largest fractional deviations are at very low flux level.
        self.assertLess(np.max(np.abs(frac_diff)), 4e-4)
        # The largest deviations are at high flux.
        self.assertLess(np.max(np.abs(delta)), 3e-2)

    def test_linearizeSpline(self):
        """Test application via LinearizeSpline, with gain, multiple times."""
        linearizer = LinearizeSpline()

        bbox = lsst.geom.Box2I(lsst.geom.Point2I(0, 0), lsst.geom.Extent2I(500, 500))
        image = makeRampImage(bbox=bbox, start=50, stop=50000, imageClass=afwImage.ImageF)
        coeffs = self.coeffs[2: 2 + 2*int(self.coeffs[0])]
        centers, values = np.split(coeffs, 2)

        image1 = image.clone()

        # This caches the LUT and applies it.
        gain = 1.5
        linearizer(image1, coeffs=coeffs, gain=gain)

        # Check that the values are good.
        interp = Akima1DInterpolator(centers * gain, values * gain, method="akima")
        arr1 = image.array.copy()
        arr1 -= interp(np.clip(arr1, centers[0] * gain, centers[-1] * gain - 0.1))

        frac_diff = (arr1.ravel() - image1.array.ravel()) / arr1.ravel()
        self.assertLess(np.max(np.abs(frac_diff)), 4e-4)

        # Re-apply with same gain.
        image2 = image.clone()
        linearizer(image2, coeffs=coeffs, gain=1.5)

        # Check this is the same values.
        np.testing.assert_array_almost_equal(image2.array, image1.array)

        # Re-apply with new gain.
        gain = 5.0
        image3 = image.clone()
        linearizer(image3, coeffs=coeffs, gain=gain)

        # Check that the values are good (again)
        interp = Akima1DInterpolator(centers * gain, values * gain, method="akima")
        arr3 = image.array.copy()
        arr3 -= interp(np.clip(arr3, centers[0] * gain, centers[-1] * gain - 0.1))

        frac_diff = (arr3.ravel() - image3.array.ravel()) / arr3.ravel()
        self.assertLess(np.max(np.abs(frac_diff)), 4e-4)

    def test_linearizeSplineNotFinite(self):
        """Test that an amplifier is set to NaN if its spline has values that
        are not finite.
        """
        n1, n2 = int(self.coeffs[0]), int(self.coeffs[1])
        single = self.coeffs[2: 2 + 2*n1].copy()
        single[n1 + 1] = np.nan
        bad1 = self.coeffs.copy()
        bad1[2 + n1 + 1] = np.nan
        bad2 = self.coeffs.copy()
        bad2[2 + 2*n1 + n2 + 1] = np.inf
        for name, linearizer, coeffs in (
            ("single", LinearizeSpline(), single),
            ("first of two", LinearizeDoubleSpline(), bad1),
            ("second of two", LinearizeDoubleSpline(), bad2),
        ):
            with self.subTest(name=name):
                # The second call uses what the first one stored.
                for i in range(2):
                    image = afwImage.ImageF(10, 10, 1000.0)
                    self.assertEqual(linearizer(image, coeffs=coeffs, gain=1.5), (False, 0))
                    self.assertTrue(np.all(np.isnan(image.array)))

    def test_linearizeDoubleSpline(self):
        """Test application via LinearizeSpline, with gain, multiple times."""

        bbox = lsst.geom.Box2I(lsst.geom.Point2I(0, 0), lsst.geom.Extent2I(500, 500))
        image = makeRampImage(bbox=bbox, start=50, stop=50000, imageClass=afwImage.ImageF)
        coeffs1 = self.coeffs[2: 2 + 2*int(self.coeffs[0])]
        coeffs2 = self.coeffs[2 + 2*int(self.coeffs[0]): 2 + 2*int(self.coeffs[0]) + 2*int(self.coeffs[1])]
        centers1, values1 = np.split(coeffs1, 2)
        centers2, values2 = np.split(coeffs2, 2)

        for mode in ["first", "second", "both"]:
            linearizer = LinearizeDoubleSpline()

            if mode == "first":
                # Ignore the second spline.
                coeffs = np.concatenate(
                    (
                        np.array([self.coeffs[0], 0], dtype=np.float64),
                        coeffs1,
                    ),
                )
            elif mode == "second":
                # Ignore the first spline (and contract).
                coeffs = np.concatenate(
                    (
                        np.array([0, self.coeffs[1]], dtype=np.float64),
                        coeffs2,
                    ),
                )
            else:
                coeffs = self.coeffs.copy()

            image1 = image.clone()

            # This caches the LUT and applies it.
            gain = 1.5
            linearizer(image1, coeffs=coeffs, gain=gain)

            # Check that the values are good.
            arr1 = image.array.copy()
            if mode in ["first", "both"]:
                interp1 = Akima1DInterpolator(centers1 * gain, values1 * gain, method="akima")
                arr1 -= interp1(np.clip(arr1, centers1[0] * gain, centers1[-1] * gain - 0.1))
            if mode in ["second", "both"]:
                interp2 = Akima1DInterpolator(centers2 * gain, values2 * gain, method="akima")
                arr1 -= interp2(np.clip(arr1, centers1[0] * gain, centers1[-1] * gain - 0.1))

            frac_diff = (arr1.ravel() - image1.array.ravel()) / arr1.ravel()
            self.assertLess(np.max(np.abs(frac_diff)), 4e-4)

            # Re-apply with same gain.
            image2 = image.clone()
            linearizer(image2, coeffs=coeffs, gain=1.5)

            # Check this is the same values.
            np.testing.assert_array_almost_equal(image2.array, image1.array)

            # Re-apply with new gain.
            gain = 5.0
            image3 = image.clone()
            linearizer(image3, coeffs=coeffs, gain=gain)

            # Check that the values are good (again)
            arr3 = image.array.copy()
            if mode in ["first", "both"]:
                interp1 = Akima1DInterpolator(centers1 * gain, values1 * gain, method="akima")
                arr3 -= interp1(np.clip(arr3, centers1[0] * gain, centers1[-1] * gain - 0.1))
            if mode in ["second", "both"]:
                interp2 = Akima1DInterpolator(centers2 * gain, values2 * gain, method="akima")
                arr3 -= interp2(np.clip(arr3, centers1[0] * gain, centers1[-1] * gain - 0.1))

            frac_diff = (arr3.ravel() - image3.array.ravel()) / arr3.ravel()
            self.assertLess(np.max(np.abs(frac_diff)), 4e-4)


class MemoryTester(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()

# **************************************************************************
# *
# * Authors:     Grigory Sharov (gsharov@mrc-lmb.cam.ac.uk)
# *
# * MRC Laboratory of Molecular Biology (MRC-LMB)
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 3 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# * GNU General Public License for more details.
# *
# * You should have received a copy of the GNU General Public License
# * along with this program; if not, write to the Free Software
# * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA
# * 02111-1307  USA
# *
# *  All comments concerning this program package may be sent to the
# *  e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************
import logging
from os.path import exists, abspath, basename

import pyworkflow.protocol.constants as cons
import pyworkflow.utils as pwutils
from pwem.emlib.image.image_readers import Dm4ImageReader
from pyworkflow.protocol import STEPS_PARALLEL
import pyworkflow.protocol.params as params
from pwem.protocols import EMProtocol
from pwem.emlib.image import ImageHandler
from pwem.objects import Movie
from pyworkflow.utils import cyanStr
from .. import Plugin, DEFECTS_FILE_EER

from ..constants import NO_FLIP, NO_ROTATION
from ..convert import parseMovieAlignment2, parseEERDefects


logger = logging.getLogger(__name__)


class ProtMotionCorrBase(EMProtocol):
    """
    Performs motion correction of electron microscopy movie frames in order to
    compensate for beam-induced specimen movement and produce stable,
    high-quality micrographs suitable for downstream analysis.

    AI Generated:

    Motion Correction Base (ProtMotionCorrBase) - User Manual
        Overview

        The Motion Correction Base protocol provides the common framework for
        correcting beam-induced motion in dose-fractionated electron microscopy
        movies. Its main objective is to estimate and compensate for the
        physical displacement that occurs during image acquisition, allowing
        the individual frames of a movie to be combined into a sharper and
        more interpretable image.

        In cryo-EM workflows, this step is one of the earliest and most
        influential stages of processing. Even small specimen movements during
        exposure can reduce high-resolution information and compromise all
        later steps such as CTF estimation, particle picking, subtomogram
        analysis, or three-dimensional reconstruction. By stabilizing the
        image before further interpretation, the protocol helps preserve the
        structural signal that is most relevant biologically.

        Inputs and General Workflow

        The protocol is intended for dose-fractionated movies acquired during
        electron microscopy experiments. Each movie consists of multiple
        sequential frames that capture the same field of view during exposure.
        Rather than treating the movie as a single image, the protocol uses
        the temporal information across frames to estimate motion and recover
        a corrected sum.

        The most common practical use is to align the full movie, compensate
        for drift, and produce a corrected micrograph that can be used for
        downstream processing. The protocol also supports workflows in which
        the aligned movie itself is preserved for later inspection or further
        computational analysis.

        Dose Weighting and Biological Signal Preservation

        One of the most important biological considerations during motion
        correction is radiation damage. As exposure progresses, later frames
        retain progressively less high-resolution information. For this
        reason, the protocol can apply dose weighting so that early frames
        contribute more strongly to high-resolution signal while later frames
        contribute mainly to low-resolution contrast.

        In practical cryo-EM analysis, dose weighting is often beneficial for
        single-particle reconstruction and tomographic workflows where the
        preservation of high-frequency information is important. In some
        situations, users may also wish to preserve non-dose-weighted sums,
        especially for procedures such as CTF estimation or for comparison
        between different processing strategies.

        Global and Local Motion Correction

        Motion in electron microscopy movies is not always uniform across the
        field of view. Entire images may drift globally, but local regions may
        also deform independently because of beam-induced specimen bending.

        To address this, the protocol supports both global correction and
        patch-based local correction. Global correction is often sufficient
        for stable specimens, thick support films, or relatively small fields
        of view. Local correction becomes especially important for large
        micrographs, flexible ice regions, or datasets where beam-induced
        deformation is spatially heterogeneous.

        From a biological perspective, local correction often improves the
        preservation of fine structural features, particularly for high-
        resolution single-particle work. However, overly aggressive local
        subdivision may become unstable when the signal in each region is too
        weak.

        Frame Grouping and Alignment Stability

        The protocol allows neighboring frames to be grouped before alignment.
        This can improve robustness when individual frames are noisy and carry
        limited signal. Grouping is particularly useful for low-dose data,
        small particles, or difficult ice conditions.

        The biological trade-off is temporal precision. Strong grouping may
        stabilize alignment but can reduce the ability to capture very rapid
        frame-to-frame movement. For most datasets, moderate grouping provides
        a practical balance between alignment stability and preservation of
        motion information.

        Gain Reference and Detector Defects

        Accurate detector correction is essential before reliable motion
        estimation can be achieved. The protocol supports gain normalization
        and detector defect handling so that systematic detector artifacts do
        not bias the motion estimates.

        In biological terms, this preprocessing step helps ensure that
        apparent intensity variation reflects specimen signal rather than
        camera imperfections. This is especially important in low-contrast
        cryo-EM data, where subtle detector artifacts may otherwise interfere
        with alignment quality or later CTF interpretation.

        EER Movie Support

        The protocol also supports Electron Event Representation data. EER
        acquisition records detector events at very high temporal resolution,
        which provides greater flexibility in frame fractionation during
        processing.

        For biological users, EER can be particularly valuable when very fine
        control of dose partitioning is desired. Proper fractionation allows
        the corrected images to preserve useful signal while maintaining
        enough frame-level information for reliable alignment. This becomes
        especially relevant in high-resolution workflows or dose-sensitive
        specimens.

        Magnification Distortion Correction

        Some datasets are affected by anisotropic magnification, where scale
        differs slightly depending on direction. The protocol includes the
        possibility of correcting this effect.

        Although often subtle, anisotropic distortion can become relevant in
        high-resolution structural studies where small geometric inaccuracies
        may propagate into downstream alignment or reconstruction. Correcting
        these distortions improves geometric consistency across the dataset.

        Validation and Practical Reliability

        Before processing begins, the protocol is intended to verify that the
        movies, frame ranges, detector corrections, and dose information are
        consistent and biologically meaningful. This protects users from
        common acquisition or metadata problems that could otherwise lead to
        misleading results.

        In routine cryo-EM practice, ensuring that dose values are accurate,
        gain references match detector dimensions, and frame ranges reflect
        the intended exposure interval is often as important as the alignment
        itself.

        Outputs and Interpretation

        The principal output of the protocol is a motion-corrected image in
        which the frames have been aligned into a stable representation of the
        recorded field of view. Depending on workflow choices, additional
        aligned movie products may also be retained.

        These outputs form the basis for many downstream analyses. Better
        motion correction generally leads to improved CTF estimation, more
        reliable particle extraction, better tomographic interpretability, and
        ultimately higher-quality structural reconstructions.

        Practical Recommendations

        For most biological applications, a sensible starting point is to use
        dose weighting together with moderate patch-based local correction.
        This usually provides a good balance between robustness and
        preservation of high-resolution information.

        When working with noisy data, moderate frame grouping often improves
        stability. When processing high-resolution datasets, careful detector
        correction and magnification correction may become increasingly
        important. For EER datasets, choosing fractionation that reflects the
        expected dose per fraction is usually one of the most important
        practical considerations.

        Final Perspective

        Motion correction is not simply a technical preprocessing operation.
        It is the step that transforms raw detector movies into biologically
        interpretable images that preserve structural information as
        faithfully as possible.

        In most cryo-EM workflows, the quality of motion correction strongly
        influences everything that follows. Thoughtful selection of dose
        weighting, local alignment behavior, detector correction, and frame
        handling is therefore essential for obtaining reliable structural
        conclusions.
    """
    _label = None
    stepsExecutionMode = STEPS_PARALLEL
    program = Plugin.getProgram()

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self.isEER = False

    # -------------------------- DEFINE param functions -----------------------
    @staticmethod
    def _defineCommonParams(form, allowDW=True):
        form.addHidden(params.GPU_LIST, params.StringParam, default='0',
                       expertLevel=cons.LEVEL_ADVANCED,
                       label="Choose GPU IDs",
                       help="GPU may have several cores. Set it to zero"
                            " if you do not know what we are talking about."
                            " First core index is 0, second 1 and so on."
                            " Motioncor can use multiple GPUs - in that case"
                            " set to i.e. *0 1 2*.")

        form.addSection(label="Motioncor params")
        if allowDW:
            form.addParam('doApplyDoseFilter', params.BooleanParam, default=True,
                          label='Apply dose filter',
                          help='Apply a dose-dependent filter to frames before '
                               'summing them. Pre-exposure and dose per frame '
                               'should be specified during movies import.')

        line = form.addLine('Number of patches',
                            help='Number of patches to be used for patch based '
                                 'alignment. Set to *0 0* to do only global motion '
                                 'correction. \n')
        line.addParam('patchX', params.IntParam, default=5, label='X')
        line.addParam('patchY', params.IntParam, default=5, label='Y')

        form.addParam('patchOverlap', params.IntParam, default=0,
                      label='Patches overlap (%)',
                      help='Specify the overlapping between patches. '
                           '\nFor example, overlap=20 means that '
                           'each patch will have a 20% overlapping \n'
                           'with its neighboring patches in each dimension.')

        line = form.addLine('Group N frames',
                            help='Group every specified number of frames by adding '
                                 'them together. The alignment is then performed on '
                                 'the summed frames. By default, no grouping is '
                                 'performed.')
        line.addParam('group', params.IntParam, default='1',
                      label='global align')
        line.addParam('groupLocal', params.IntParam, default='4',
                      label='local align')

        form.addParam('tol', params.FloatParam, default='0.2',
                      expertLevel=cons.LEVEL_ADVANCED,
                      label='Tolerance (px)',
                      help='Tolerance for iterative alignment, default *0.2px*.')
        if allowDW:
            form.addParam('doSaveUnweightedMic', params.BooleanParam, default=False,
                          condition='doApplyDoseFilter',
                          label="Save unweighted images?",
                          help="Aligned but non-dose weighted images are sometimes "
                               "useful in CTF estimation, although there is no "
                               "difference in most cases.")

        form.addParam('extraParams2', params.StringParam, default='',
                      expertLevel=cons.LEVEL_ADVANCED,
                      label='Additional parameters',
                      help="Extra command line parameters. See MotionCor help.")

        form.addSection(label="Gain and defects")
        form.addParam('gainRot', params.EnumParam,
                      choices=['no rotation', '90 degrees',
                               '180 degrees', '270 degrees'],
                      label="Rotate gain reference:",
                      default=NO_ROTATION,
                      display=params.EnumParam.DISPLAY_COMBO,
                      help="Rotate gain reference counter-clockwise.")

        form.addParam('gainFlip', params.EnumParam,
                      choices=['no flip', 'upside down', 'left right'],
                      label="Flip gain reference:", default=NO_FLIP,
                      display=params.EnumParam.DISPLAY_COMBO,
                      help="Flip gain reference after rotation.")

        form.addParam('defectFile', params.FileParam, allowsNull=True,
                      label='Camera defects file',
                      help='Defect file that stores entries of defects on camera.\n'
                           'Each entry corresponds to a rectangular region in image. '
                           'The pixels in such a region are replaced by '
                           'neighboring good pixel values. Each entry contains '
                           '4 integers x, y, w, h representing the x, y '
                           'coordinates of the lower left corner, width, and '
                           'height, respectively.')

        form.addParam('defectMap', params.FileParam, allowsNull=True,
                      label='Camera defects map',
                      help='1. Defect map is a binary (0 or 1) map where defective '
                           ' pixels are assigned value of 1 and good pixels have '
                           'value of 0.\n2. The defective pixels are corrected '
                           'with a random pick of good pixels in its neighborhood. '
                           '\n3. This is map must have the same dimension and '
                           'orientation as the input movie frame.\n4. This map '
                           'can be provided as either MRC or TIFF file that has '
                           'MRC mode of 0 or 5 (unsigned 8 bit).')

        form.addSection("EER")
        form.addParam('EERtext', params.LabelParam,
                      label="These options are ignored for non-EER movies.")
        form.addParam('eerGroup', params.IntParam, default=8,
                      label='EER fractionation',
                      help="The number of hardware frames to group into one "
                           "fraction. This option is relevant only for Falcon 4 "
                           "movies in the EER format. Falcon 4 operates at "
                           "248 frames/s.\nFractionate such that each fraction "
                           "has about 0.5 to 1.25 e/A2.")
        form.addParam('eerSampling', params.EnumParam, default=0,
                      choices=['1x', '2x', '4x'],
                      display=params.EnumParam.DISPLAY_HLIST,
                      label='EER upsampling',
                      help="EER upsampling (1x = 4K, 2x = 8K, 3x=16K)")

        form.addSection(label="Mag. correction")
        form.addParam('doMagCor', params.BooleanParam, default=False,
                      label='Correct anisotropic magnification?',
                      help='Correct anisotropic magnification by '
                           'stretching image along the major axis, '
                           'the axis where the lower magnification is '
                           'detected.')
        form.addParam('scaleMaj', params.FloatParam, default=1.0,
                      condition='doMagCor',
                      label='Major scale factor')
        form.addParam('scaleMin', params.FloatParam, default=1.0,
                      condition='doMagCor',
                      label='Minor scale factor')
        form.addParam('angDist', params.FloatParam, default=0.0,
                      condition='doMagCor',
                      label='Distortion angle (deg)')

        form.addParallelSection(threads=1, mpi=1)

    # --------------------------- STEPS functions -----------------------------
    def _convertInputStep(self):
        logger.info(cyanStr('Converting the inputs (gain, dark and /or EER)...'))
        inputMovies = self.getInputMovies()
        self._prepareEERFiles()
        pwutils.makePath(self._getExtraPath('DONE'))

        # Convert gain
        gain = inputMovies.getGain()
        inputMovies.setGain(self.__convertCorrectionImage(gain))

        # Convert dark
        dark = inputMovies.getDark()
        inputMovies.setDark(self.__convertCorrectionImage(dark))

    def _prepareEERFiles(self):
        """ Parse .gain file for defects and create dose distribution file.
        EER gain must be parsed before conversion to mrc. """
        gainFile = self.getInputMovies().getGain()
        if self.isEER and gainFile:
            defects = parseEERDefects(gainFile)
            if defects:
                with open(self._getExtraPath(DEFECTS_FILE_EER), "w") as f:
                    for d in defects:
                        f.write(" ".join(str(i) for i in d) + "\n")
        if self.isEER:
            # write FmIntFile
            numbOfFrames = self._getNumberOfFrames()
            if self.doApplyDoseFilter:
                if self.getClassName() == "ProtTsMotionCorr":
                    acqOrder = 1
                else:
                    acqOrder = None
                _, dose = self._getCorrectedDose(acqOrder)
            else:
                dose = 0.0
            with open(self._getExtraPath("FmIntFile.txt"), "w") as f:
                f.write(f"{numbOfFrames} {self.eerGroup.get()} {dose}")

    def allowsDelete(self, obj):
        return True

    # --------------------------- INFO functions ------------------------------
    def _validate(self):
        errors = []
        inputMovies = self.getInputMovies()

        # check if the first movie exists
        firstMovie = inputMovies.getFirstItem()
        if not isinstance(firstMovie, Movie):
            firstMovie = firstMovie.getFirstItem()

        if not exists(firstMovie.getFileName()):
            errors.append("The input movie files do not exist!!! "
                          "Since usually input movie files are symbolic links, "
                          "please check that links are not broken if you "
                          "moved the project folder. ")

        # check frames range
        lastFrame = self._getNumberOfFrames()
        self.isEER = pwutils.getExt(firstMovie.getFileName()) == ".eer"
        if self.isEER:
            if self.alignFrame0.get() != 1 or self.alignFrameN.get() not in [0, lastFrame]:
                errors.append(f"For EER data please set frame range "
                              f"from 1 to 0 (or 1 to {lastFrame}).")

        msg = f"Frames range must be within 1 - {lastFrame}"
        if self.alignFrameN.get() > 0:
            if not (1 <= self.alignFrame0 < lastFrame):
                errors.append(msg)
            if self.alignFrameN > lastFrame:
                errors.append(msg)
            if self.alignFrame0 >= self.alignFrameN:
                errors.append(msg)

        # check dose for DW
        acq = inputMovies.getAcquisition()
        if self.doApplyDoseFilter:
            dose = acq.getDosePerFrame()
            if dose is None or dose < 0.00001:
                errors.append("Input movies do not contain the dose information, "
                              "dose-weighting can not be performed.")

        # check gain dimensions and extension
        if inputMovies.getGain() and exists(inputMovies.getGain()):
            ih = ImageHandler()
            gain = inputMovies.getGain()
            gainx, gainy, _, _ = ih.getDimensions(gain)
            movie = firstMovie.getFileName()
            imgx, imgy, _, _ = ih.getDimensions(movie)

            if sorted([gainx, gainy]) != sorted([imgx, imgy]):
                errors.append(f"Gain image dimensions ({gainx} x {gainy}) "
                              f"do not match the movies ({imgx} x {imgy})!")

        return errors

    def _methods(self):
        methods = []

        if self.doApplyDoseFilter:
            methods.append(' - Applied dose filtering')
        if self.patchX > 1 and self.patchY > 1:
            methods.append(' - Used patch-based alignment')
        if self.group > 1:
            methods.append(f' - Grouped {self.group} frames')

        return methods

    # --------------------------- UTILS functions -----------------------------
    def getInputMovies(self):
        """ Should be implemented in subclasses. """
        raise NotImplementedError

    def _getMcArgs(self, acqOrder=None):
        """ Prepare most arguments for the binary. """
        inputMovies = self.getInputMovies()

        # default values for motioncor are (1, 1)
        cropDimX = self.cropDimX.get() or 1
        cropDimY = self.cropDimY.get() or 1

        frame0, frameN = self._getFramesRange()
        numbOfFrames = self._getNumberOfFrames()

        # reset values = 1 to 0 (motioncor does it automatically,
        # but we need to keep this for consistency)
        if self.patchX.get() == 1:
            self.patchX.set(0)
        if self.patchY.get() == 1:
            self.patchY.set(0)
        # Trunc value
        truncVal = numbOfFrames - frameN
        if self.isEER or frameN == 0:
            truncVal = 0
        argsDict = {
            '-Throw': 0 if self.isEER else (frame0 - 1),
            '-Trunc': truncVal,
            '-Patch': f"{self.patchX} {self.patchY}",
            '-MaskCent': f"{self.cropOffsetX} {self.cropOffsetY}",
            '-MaskSize': f"{cropDimX} {cropDimY}",
            '-FtBin': self.binFactor.get(),
            '-Tol': self.tol.get(),
            '-PixSize': inputMovies.getSamplingRate(),
            '-kV': inputMovies.getAcquisition().getVoltage(),
            '-Cs': inputMovies.getAcquisition().getSphericalAberration(),
            '-AmpContrast': inputMovies.getAcquisition().getAmplitudeContrast(),
            '-OutStack': 1 if self.doSaveMovie else 0,
            '-Gpu': '%(GPU)s',
            '-SumRange': "0.0 0.0",  # switch off writing out DWS,
            # '-LogDir': './'
            # '-FmRef': 0
        }
        if self.isEER:
            argsDict.update({'-EerSampling': self.eerSampling.get() + 1,
                             '-FmIntFile': self._getExtraPath("FmIntFile.txt")})

        if self.doApplyDoseFilter:
            preExp, dose = self._getCorrectedDose(acqOrder)
            argsDict['-InitDose'] = preExp if preExp > 0.001 else 0
            if not self.isEER:
                argsDict['-FmDose'] = dose

        argsDict['-Group'] = f'{self.group.get()} {self.groupLocal.get()}'

        if self.splitEvenOdd:
            argsDict['-SplitSum'] = 1
        if self.defectFile.get():
            argsDict['-DefectFile'] = self.defectFile.get()
        elif self.defectMap.get():
            argsDict['-DefectMap'] = self.defectMap.get()
        elif exists(self._getExtraPath(DEFECTS_FILE_EER)):
            argsDict['-DefectFile'] = self._getExtraPath(DEFECTS_FILE_EER)

        if inputMovies.getGain():
            argsDict.update({'-Gain': f'"{inputMovies.getGain()}"',
                             '-RotGain': self.gainRot.get(),
                             '-FlipGain': self.gainFlip.get()})

        if inputMovies.getDark():
            argsDict['-Dark'] = inputMovies.getDark()

        patchOverlap = self.getAttributeValue('patchOverlap')
        if patchOverlap:  # 0 or None is False
            argsDict['-Patch'] += f" {patchOverlap}"

        if self.doMagCor:
            argsDict['-Mag'] = f"{self.scaleMaj} {self.scaleMin} {self.angDist}"

        return argsDict

    @staticmethod
    def _getInputFormat(inputFn, absPath=False):
        if absPath:
            inputFn = abspath(inputFn)
        else:
            inputFn = basename(inputFn)
        ext = pwutils.getExt(inputFn).lower()
        if ext in ['.mrc', '.mrcs']:
            args = f' -InMrc "{inputFn}" '
        elif ext in ['.tif', '.tiff']:
            args = f' -InTiff "{inputFn}" '
        elif ext == '.eer':
            args = f' -InEer "{inputFn}" '
        else:
            raise ValueError(f"Unsupported format: {ext}")

        return args

    def _getFramesRange(self):
        """ Returns frames range for alignment. """
        if self.isEER:
            return self.alignFrame0.get(), self.alignFrameN.get() // self.eerGroup.get()
        else:
            return self.alignFrame0.get(), self.alignFrameN.get()

    def _getBinFactor(self):
        # Reimplement this method
        if not self.isEER:
            return self.binFactor.get()
        else:
            return self.binFactor.get() / (self.eerSampling.get() + 1)

    def _getMovieLogFile(self, movie):
        """ Should be implemented in subclasses. """
        raise NotImplementedError

    def _getMovieShifts(self, movie):
        """ Returns the x and y shifts for the alignment of this movie.
        The shifts are in pixels irrespective of any binning.
        """
        logPath = self._getExtraPath(self._getMovieLogFile(movie))
        xShifts, yShifts = parseMovieAlignment2(logPath)

        return xShifts, yShifts

    def _getNumberOfFrames(self):
        """ Dirty hack because of https://github.com/scipion-em/scipion-em-tomo/issues/334 """
        _, frames, _ = self.__getFramesRange()
        if not frames:
            frames = self.getInputMovies().getFirstItem().getDim()[2]

        return frames

    def _getDoseParams(self):
        """ Precalculate params in advance. """
        acq = self.getInputMovies().getAcquisition()
        preExp = acq.getDoseInitial()
        dose = acq.getDosePerFrame()

        return acq, preExp, dose

    def __getFramesRange(self):
        """ Returns frames range for input movies. """
        return self.getInputMovies().getFramesRange()

    def _getCorrectedDose(self, acqOrder=None):
        """ Reimplement this because of a special tomo case. """
        acq, preExp, dose = self._getDoseParams()

        if acqOrder is not None:
            # in tomo case dose = dosePerTilt
            preExp += (acqOrder - 1) * dose
            dosePerFrame = dose / self._getNumberOfFrames() if dose else 0.0
            return preExp, dosePerFrame
        else:
            firstFrame, _, _ = self.__getFramesRange()
            preExp += dose * (firstFrame - 1)
            return preExp, dose

    def __convertCorrectionImage(self, image):
        """ Reimplement to convert dm4 gain only. """
        if image is None:
            return None
        elif image.endswith(".dm4"):
            # Get final correction image file
            finalName = self._getExtraPath(pwutils.replaceBaseExt(image, "mrc"))

            if not exists(finalName):
                Dm4ImageReader.dmToMrc(image, finalName)
                logger.info(cyanStr(f"Converting {image} to {finalName}"))

            # return final name
            return abspath(finalName)
        else:
            return image

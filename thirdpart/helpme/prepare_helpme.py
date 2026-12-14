#!/usr/bin/env python3
"""Patch the bundled standalone helPME header in the build directory.

The FFT plan, reciprocal cache and compressed convolution edits depend on
specific upstream declarations. Fail generation if those declarations change.
"""
import argparse
from pathlib import Path
import re


def repair(text):
    start = text.index('class FFTWWrapper {')
    end = text.index('\n};', start) + 3
    original = text[start:end]
    if "typename typeinfo::Plan forwardPlan_ = nullptr;" not in original:
        raise RuntimeError("helPME FFT wrapper has an unsupported plan layout")
    code = original
    plans = [
        "forwardPlan_",
        "inversePlan_",
        "forwardInPlacePlan_",
        "inverseInPlacePlan_",
        "realToComplexPlan_",
        "complexToRealPlan_",
    ]
    declarations = original
    declared_plans = re.findall(
        r"^\s*(?:typename typeinfo::Plan|Plan)\s+(\w+)\b[^;\n]*;",
        declarations,
        re.MULTILINE,
    )
    metadata = re.findall(
        r"^\s*(?:size_t|unsigned)\s+(\w+)\b[^;\n]*;",
        declarations,
        re.MULTILINE,
    )
    if sorted(declared_plans) != sorted(plans) or sorted(metadata) != [
        "fftDimension_",
        "transformFlags_",
    ]:
        raise RuntimeError("helPME FFT wrapper has unsupported ownership members")

    def replace_once(old, new):
        nonlocal code
        if code.count(old) != 1:
            raise RuntimeError('helPME FFT ownership patch does not match: ' + old)
        code = code.replace(old, new)

    # This revision already owns plans, but swaps uninitialized dimension
    # metadata out of default temporaries. Use the same complete owner.
    for plan in plans:
        replace_once('typename typeinfo::Plan ' + plan + ' = nullptr;',
                     'typename typeinfo::Plan ' + plan + ';')
    first = code.index('    FFTWWrapper(const FFTWWrapper &other) = delete;')
    last = code.index('    ~FFTWWrapper()', first)
    last = code.index('\n    }', last) + len('\n    }')
    code = code[:first] + code[last:]
    for plan in plans:
        replace_once('typename typeinfo::Plan ' + plan + ';',
                     'typename typeinfo::Plan ' + plan + '{};')
    replace_once('size_t fftDimension_;', 'size_t fftDimension_ = 0;')
    replace_once('unsigned transformFlags_;', 'unsigned transformFlags_ = 0;')
    members = plans + ['fftDimension_', 'transformFlags_']
    swap = '\n'.join('        std::swap(' + name + ', other.' + name + ');' for name in members)
    replace_once('    FFTWWrapper() {}', '''    FFTWWrapper() = default;
    FFTWWrapper(const FFTWWrapper&) = delete;
    FFTWWrapper& operator=(const FFTWWrapper&) = delete;
    FFTWWrapper(FFTWWrapper&& other) noexcept { swap(other); }
    FFTWWrapper& operator=(FFTWWrapper&& other) noexcept {
        if (this != &other) { destroy(); swap(other); }
        return *this;
    }
    ~FFTWWrapper() { destroy(); }
    void swap(FFTWWrapper& other) noexcept {
''' + swap + '''
    }''')
    new_destroy = '    void destroy() noexcept {\n' + ''.join(
        '        if (' + name + ') { typeinfo::DestroyPlan(' + name + '); ' + name + ' = {}; }\n'
        for name in plans) + '''        // FFTW global caches are process-owned, not owned by one PME instance.
    }'''
    code = code[:-3] + '\n' + new_destroy + code[-3:]
    text = text[:start] + code + text[end:]
    if '~PMEInstance' in text:
        raise RuntimeError('unexpected upstream PME destructor')

    # A tiny negative fractional coordinate can round to exactly one after wrapping.
    # Keep spline construction and both grid indexing passes on the same periodic image.
    for axis in "abc":
        coord = axis + "Coord"
        wrap = f"{coord} -= floor({coord});"
        if text.count(wrap) != 3:
            raise RuntimeError("helPME fractional coordinate patch does not match")
        text = text.replace(wrap, wrap + f" if ({coord} >= 1) {{ {coord} = 0; }}")

    # Grid-scaled reciprocal vectors depend on the mesh in both algorithms.
    # Upstream refreshed them only in conventional PME when the box was fixed.
    # Multiplication by H^{-T} diag(grid) scales reciprocal matrix columns.
    for axis, name in enumerate('ABC'):
        old = 'scaledRecVecs_.row(' + str(axis) + ') *= gridDimension' + name + '_;'
        if text.count(old) != 2:
            raise RuntimeError('helPME scaled reciprocal column patch does not match')
        text = text.replace(old, old.replace('.row(', '.col('))
    scaled = '                scaledRecVecs_ = recVecs_.clone();\n' + ''.join(
        '                scaledRecVecs_.col(' + str(axis) + ') *= gridDimension' + name + '_;\n'
        for axis, name in enumerate('ABC'))
    marker = '            // Set up function pointers by instantiating the appropriate evaluation functions.'
    if text.count(scaled) != 1 or text.count(marker) != 1:
        raise RuntimeError('helPME grid-scaled reciprocal cache patch does not match')
    text = text.replace(scaled, '')
    text = text.replace(marker, scaled.replace('                ', '            ') + '\n' + marker)
    condition = 'if (kappaHasChanged_ || rPowerHasChanged_ || gridDimensionHasChanged_ || splineOrderHasChanged_ ||'
    if text.count(condition) != 1:
        raise RuntimeError('helPME reciprocal range cache patch does not match')
    text = text.replace(condition, 'if (reciprocalSumDimensionHasChanged_ || kappaHasChanged_ || rPowerHasChanged_ || gridDimensionHasChanged_ || splineOrderHasChanged_ ||')
    # Private native adapter calls computeEFVRec only. Repair its real-basis
    # convolution without changing the compressed transform or integer cutoff.
    start = text.index('    static Real convolveEVCompressedImpl(')
    body = text.index('{', start)
    end, depth = body + 1, 1
    while depth:
        depth += (text[end] == '{') - (text[end] == '}')
        end += 1
    signature = " ".join(text[start:body].split())
    expected_signature = (
        "static Real convolveEVCompressedImpl(int myNx, int myNy, int myNz, "
        "int startX, int startY, int startZ, Real scaleFactor, "
        "const Real *__restrict__ gridPtrIn, Real *__restrict__ gridPtrOut, "
        "const RealMat &boxInv, Real volume, Real kappa, const Real *xMods, "
        "const Real *yMods, const Real *zMods, const int *xMVals, "
        "const int *yMVals, const int *zMVals, RealMat &virial, int nThreads)"
    )
    if signature != expected_signature:
        raise RuntimeError(
            "helPME compressed EFV convolution has an unsupported interface"
        )
    convolution = Path(__file__).with_name("helpme_compressed_efv.inc").read_text()
    convolution = convolution.replace('M_PI', 'HELPME_PI').replace('SQRTPI', 'HELPME_SQRTPI')
    text = text[:body+1] + '\n' + convolution + '    }' + text[end:]
    count = len(re.findall(r'\bnamespace\s+helpme\b', text))
    if count == 0:
        raise RuntimeError('helPME namespace was not found')
    text = re.sub(r'\bnamespace(\s+)helpme\b', r'namespace\1psiqmd_native_helpme', text)
    text = re.sub(r'\bhelpme::', 'psiqmd_native_helpme::', text)
    return text


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    result = repair(args.input.read_text())
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(result)


if __name__ == '__main__':
    main()

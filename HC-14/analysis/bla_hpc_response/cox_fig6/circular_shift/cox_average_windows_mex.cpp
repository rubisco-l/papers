// Optional native window-summing kernel. MATLAB generates shifts and computes statistics.
#include "mex.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <thread>
#include <vector>

template<class T>
void averageReal(const T* x, const uint32_t* centers, double* result,
                 mwSize trials, mwSize lags, int first, mwSize begin, mwSize end) {
    for (mwSize rep = begin; rep < end; ++rep) {
        double* mean = result + rep * lags;
        for (mwSize j = 0; j < trials; ++j) {
            const T* window = x + static_cast<mwSignedIndex>(centers[rep*trials+j]) - 1 + first;
            for (mwSize lag = 0; lag < lags; ++lag)
                mean[lag] += static_cast<double>(window[lag]);
        }
        for (mwSize lag = 0; lag < lags; ++lag)
            mean[lag] /= static_cast<double>(trials);
    }
}

template<class T>
void averageComplex(const T* x, const uint32_t* centers, mxComplexDouble* result,
                    mwSize trials, mwSize lags, int first, mwSize begin, mwSize end) {
    for (mwSize rep = begin; rep < end; ++rep) {
        mxComplexDouble* mean = result + rep * lags;
        for (mwSize j = 0; j < trials; ++j) {
            const T* window = x + static_cast<mwSignedIndex>(centers[rep*trials+j]) - 1 + first;
            for (mwSize lag = 0; lag < lags; ++lag) {
                mean[lag].real += static_cast<double>(window[lag].real);
                mean[lag].imag += static_cast<double>(window[lag].imag);
            }
        }
        for (mwSize lag = 0; lag < lags; ++lag) {
            mean[lag].real /= static_cast<double>(trials);
            mean[lag].imag /= static_cast<double>(trials);
        }
    }
}

template<class F>
void splitRepetitions(mwSize workers, mwSize reps, F job) {
    std::vector<std::thread> pool;
    pool.reserve(workers-1);
    for (mwSize worker = 1; worker < workers; ++worker)
        pool.emplace_back(job,worker*reps/workers,(worker+1)*reps/workers);
    job(0,reps/workers);
    for (auto& task : pool)
        task.join();
}

void mexFunction(int nlhs, mxArray* out[], int nrhs, const mxArray* in[]) {
    if (nlhs != 1 || nrhs != 5 || !(mxIsSingle(in[0]) || mxIsDouble(in[0]))
        || mxIsSparse(in[0]) || !mxIsUint32(in[1]) || mxIsComplex(in[1]))
        mexErrMsgIdAndTxt("cox:average:arguments","Expected signal, uint32 centers, first lag, last lag and worker count.");
    for (int k=2; k<5; ++k) {
        if (!mxIsDouble(in[k]) || mxIsComplex(in[k]) || mxGetNumberOfElements(in[k])!=1)
            mexErrMsgIdAndTxt("cox:average:scalar","Lags and worker count must be double scalars.");
        const double value = mxGetScalar(in[k]);
        if (!std::isfinite(value) || value!=std::floor(value) || std::abs(value)>1e6)
            mexErrMsgIdAndTxt("cox:average:scalar","Invalid integer parameter.");
    }
    const int first = static_cast<int>(mxGetScalar(in[2]));
    const int last = static_cast<int>(mxGetScalar(in[3]));
    const mwSize trials = mxGetM(in[1]);
    const mwSize reps = mxGetN(in[1]);
    const auto n = static_cast<mwSignedIndex>(mxGetNumberOfElements(in[0]));
    const auto* centers = mxGetUint32s(in[1]);
    if (!trials || !reps || last<first)
        mexErrMsgIdAndTxt("cox:average:empty","Invalid anchor or lag dimensions.");
    for (mwSize i = 0; i < trials*reps; ++i) {
        const mwSignedIndex center = centers[i];
        if (center+first<1 || center+last>n)
            mexErrMsgIdAndTxt("cox:average:bounds","Anchor window outside signal.");
    }
    const mwSize lags = last-first+1;
    const mwSize workers = std::min<mwSize>(reps, std::clamp(static_cast<int>(mxGetScalar(in[4])),1,16));
    const bool complex = mxIsComplex(in[0]);
    out[0] = mxCreateDoubleMatrix(lags,reps,complex ? mxCOMPLEX : mxREAL);
    // Only POD inputs and disjoint output columns are accessed by worker threads.
    if (complex) {
        auto* y = mxGetComplexDoubles(out[0]);
        if (mxIsSingle(in[0])) {
            auto* x = mxGetComplexSingles(in[0]);
            splitRepetitions(workers,reps,[&](mwSize a,mwSize b) {
                averageComplex(x,centers,y,trials,lags,first,a,b);
            });
        } else {
            auto* x = mxGetComplexDoubles(in[0]);
            splitRepetitions(workers,reps,[&](mwSize a,mwSize b) {
                averageComplex(x,centers,y,trials,lags,first,a,b);
            });
        }
    } else {
        auto* y = mxGetDoubles(out[0]);
        if (mxIsSingle(in[0])) {
            auto* x = mxGetSingles(in[0]);
            splitRepetitions(workers,reps,[&](mwSize a,mwSize b) {
                averageReal(x,centers,y,trials,lags,first,a,b);
            });
        } else {
            auto* x = mxGetDoubles(in[0]);
            splitRepetitions(workers,reps,[&](mwSize a,mwSize b) {
                averageReal(x,centers,y,trials,lags,first,a,b);
            });
        }
    }
}

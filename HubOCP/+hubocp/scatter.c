/* Fixed-pattern assembly of local collocation derivatives.
 * plan = kernel(S, rows, cols)       rows == 0 denotes an objective term
 * [J,g] = kernel(S, plan, cells)     new nonzero values, never alias S
 * H = kernel(S, plan, cells)         no objective terms permitted here
 *
 * Positive int32 entries are 1-based positions in the structure of S.
 * Negative entries are minus the 1-based position in g. Indices in the
 * sparse matrices themselves remain MATLAB mwIndex throughout.
 */
#include "mex.h"
#include <stdint.h>
#include <math.h>

static void require(int ok, const char *message) {
    if (!ok) mexErrMsgIdAndTxt("hubocp:Scatter", "%s", message);
}

static int denseDouble(const mxArray *v) {
    return v && mxIsDouble(v) && !mxIsSparse(v) && !mxIsComplex(v);
}

static mxArray *planFor(const mxArray *s, const mxArray *rows, const mxArray *cols) {
    const mwSize nr = mxGetM(s), nc = mxGetN(s);
    const mwIndex *jc = mxGetJc(s), *ir = mxGetIr(s);
    const mwSize len = mxGetNumberOfElements(rows);
    require(denseDouble(rows) && denseDouble(cols) && len == mxGetNumberOfElements(cols),
            "Expected equally sized real, dense triplet indices.");
    const double *ri = mxGetDoubles(rows), *ci = mxGetDoubles(cols);
    mxArray *result = mxCreateNumericMatrix(len, 1, mxINT32_CLASS, mxREAL);
    int32_T *map = mxGetInt32s(result);
    for (mwIndex i = 0; i < len; ++i) {
        const double r = ri[i], c = ci[i];
        require(c >= 1 && c <= nc && r >= 0 && r <= nr && c == floor(c) && r == floor(r),
                "Invalid coordinate for this sparse structure.");
        if (r == 0) { map[i] = -(int32_T)c; continue; }
        const mwIndex col = (mwIndex)c - 1, row = (mwIndex)r - 1;
        mwIndex first = jc[col], end = jc[col + 1];
        while (first < end) {
            const mwIndex mid = first + (end - first)/2;
            if (ir[mid] < row) first = mid + 1;
            else end = mid;
        }
        require(first < jc[col+1] && ir[first] == row, "Triplet outside the sparse structure.");
        map[i] = (int32_T)(first + 1);
    }
    return result;
}

void mexFunction(int nlhs, mxArray **out, int nrhs, const mxArray **in) {
    require(nrhs == 3 && nlhs >= 1 && nlhs <= 2, "Wrong number of arguments.");
    const mxArray *s = in[0];
    require(mxIsSparse(s) && mxIsDouble(s) && !mxIsComplex(s), "Expected a real sparse template.");
    const mwSize nr = mxGetM(s), nc = mxGetN(s);
    const mwIndex *jc = mxGetJc(s), *ir = mxGetIr(s);
    const mwIndex nz = jc[nc];
    require(nz <= INT32_MAX && nc <= INT32_MAX, "32-bit scatter plan exceeded. Use MATLAB assembly.");
    if (!mxIsCell(in[2])) {
        require(nlhs == 1, "A plan has one output.");
        out[0] = planFor(s, in[1], in[2]);
        return;
    }
    require(mxIsInt32(in[1]) && !mxIsSparse(in[1]) && !mxIsComplex(in[1]), "Invalid plan type.");
    const mwSize len = mxGetNumberOfElements(in[1]);
    const int32_T *plan = mxGetInt32s(in[1]);
    out[0] = mxCreateSparse(nr, nc, nz ? nz : 1, mxREAL);
    double *v = mxGetDoubles(out[0]), *g = NULL;
    if (nlhs == 2) {
        out[1] = mxCreateDoubleMatrix(nc, 1, mxREAL);
        g = mxGetDoubles(out[1]);
    }
    const mwSize blocks = mxGetNumberOfElements(in[2]);
    mwSize cursor = 0;
    for (mwIndex k = 0; k < blocks; ++k) {
        const mxArray *a = mxGetCell(in[2], k);
        if (!a) continue;
        require(denseDouble(a), "Expected real dense values per block.");
        const mwSize count = mxGetNumberOfElements(a);
        require(count <= len - cursor, "Too many local values.");
        const double *src = mxGetDoubles(a);
        for (mwIndex j = 0; j < count; ++j) {
            const int32_T id = plan[cursor++];
            if (id > 0 && (mwIndex)id <= nz) v[id-1] += src[j];
            else if (id < 0 && g && id >= -(int32_T)nc) g[-id-1] += src[j];
            else mexErrMsgIdAndTxt("hubocp:Scatter", "Invalid destination in scatter plan.");
        }
    }
    require(cursor == len, "Not enough local values.");
    /* Match sparse(I,J,V). Drop exact cancellations in the numeric output,
     * retaining the structural template for later iterates. */
    mwIndex *oj = mxGetJc(out[0]), *oi = mxGetIr(out[0]);
    mwIndex used = 0;
    for (mwIndex col = 0; col < nc; ++col) {
        oj[col] = used;
        for (mwIndex j = jc[col]; j < jc[col+1]; ++j) {
            if (v[j] != 0.0) {
                oi[used] = ir[j];
                v[used++] = v[j];
            }
        }
    }
    oj[nc] = used;
}

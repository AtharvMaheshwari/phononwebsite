/*
 * Web Worker that solves the runtime eigenproblem q-point by q-point and
 * connects the bands as soon as each q-point is solved (bandconnection.js).
 * Built as its own bundle (build/bandconnectionworker.js, see
 * rollup.config.mjs) and driven by solveAndConnectRuntimeBands().
 * Replies, per q-point: { id, qIndex, freqs, re, im, n, dim, order }
 * (eigenvalues and eigenvectors in solver order, unchanged), then
 * { id, done: true, stats }.
 */
import { solveHermitianEigenSystem } from './dynamicalmatrix.js';
import { connectPathAsync, makeRefinementSolver, packComplexVectors } from './bandconnection.js';

self.onmessage = async (event) => {
    const { id, payload, kpoints, qDirections, lineBreaks, options } = event.data;
    try {
        const stats = await connectPathAsync({
            kpoints,
            lineBreaks,
            options: options || {},
            solveAt: makeRefinementSolver(payload),
            solveIndex: async (q) => {
                const es = await solveHermitianEigenSystem(payload, kpoints[q], qDirections ? qDirections[q] : null);
                return { freqs: Float64Array.from(es.eigenvaluesCm1), packed: packComplexVectors(es.eigenvectors) };
            },
            onPoint: (q, solved, order) => {
                const { freqs, packed } = solved;
                const orderArr = Int32Array.from(order);
                self.postMessage(
                    { id, qIndex: q, freqs, re: packed.re, im: packed.im, n: packed.n, dim: packed.dim, order: orderArr },
                    [freqs.buffer, packed.re.buffer, packed.im.buffer, orderArr.buffer],
                );
            },
        });
        self.postMessage({ id, done: true, stats });
    } catch (error) {
        self.postMessage({ id, error: String(error && error.stack || error) });
    }
};

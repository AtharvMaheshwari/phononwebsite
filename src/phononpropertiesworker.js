/*
 * Web Worker running PhononPropertyCalculator.computeModes() (eagerly, when a
 * material is loaded) and computeProperties() (on demand) off the main
 * thread. Built as its own bundle (build/phononpropertiesworker.js, see
 * rollup.config.mjs) and driven by computeAndApplyModes() and
 * ensureEigenvectorProperties() in phonon_properties.js; the data layout is in
 * phononpropertiestransfer.js.
 */
import { PhononPropertyCalculator } from './phonon_properties.js';
import { unpackPhonon, computeForTransfer } from './phononpropertiestransfer.js';

self.onmessage = (event) => {
    const { id, type, payload, state } = event.data;
    try {
        const phonon = unpackPhonon(payload);
        if (type === 'properties') {
            const result = new PhononPropertyCalculator(phonon).computeProperties(state);
            self.postMessage({ id, reply: { result } });
        } else {
            const { reply, transfer } = computeForTransfer(phonon, (ph) => new PhononPropertyCalculator(ph).computeModes());
            self.postMessage({ id, reply }, transfer);
        }
    } catch (error) {
        self.postMessage({ id, error: String(error && error.stack || error) });
    }
};

/*
 * Web Worker running PhononPropertyCalculator.computeAll() off the main
 * thread. Built as its own bundle (build/phononpropertiesworker.js, see
 * rollup.config.mjs) and driven by computeAndApplyProperties() in
 * phonon_properties.js; the data layout is in phononpropertiestransfer.js.
 */
import { PhononPropertyCalculator } from './phonon_properties.js';
import { unpackPhonon, computeForTransfer } from './phononpropertiestransfer.js';

self.onmessage = (event) => {
    const { id, payload } = event.data;
    try {
        const phonon = unpackPhonon(payload);
        const { reply, transfer } = computeForTransfer(phonon, (ph) => new PhononPropertyCalculator(ph).computeAll());
        self.postMessage({ id, reply }, transfer);
    } catch (error) {
        self.postMessage({ id, error: String(error && error.stack || error) });
    }
};

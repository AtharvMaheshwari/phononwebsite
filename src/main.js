import $ from 'jquery';
import * as THREE from 'three';
import Highcharts from 'highcharts';
import jsyaml from 'js-yaml';
import Detector from '../libs/Detector.js';
import '../libs/CCapture.js';
import GIFLib from '../libs/gif.js';
import { Complex } from './legacycomplex.js';

// Import your own classes (adjust the path as needed)
import { VibCrystal, PhononHighcharts, PhononWebpage } from './phononwebsite.js';
import { SymmetryVisualizer } from './symmetryvisualizer.js';

if (THREE.ColorManagement && typeof THREE.ColorManagement.enabled === 'boolean') {
    THREE.ColorManagement.enabled = false;
}

function resolveGifConstructor(mod) {
    if (typeof mod === 'function') {
        return mod;
    }
    if (mod && typeof mod.default === 'function') {
        return mod.default;
    }
    if (mod && typeof mod.GIF === 'function') {
        return mod.GIF;
    }
    return null;
}

// Keep legacy globals available for modules still using the old global style.
globalThis.THREE = THREE;
globalThis.$ = $;
globalThis.jQuery = $;
globalThis.Highcharts = Highcharts;
globalThis.Complex = Complex;
globalThis.jsyaml = jsyaml;
const GIF = resolveGifConstructor(GIFLib);
if (GIF) {
    globalThis.GIF = GIF;
}

// Now use your classes as before
const v = new VibCrystal($('#vibcrystal'));
const d = new PhononHighcharts($('#highcharts'));
const p = new PhononWebpage(v, d);

//set dom objects phononwebsite
p.setMaterialsList( $('#mat') );
p.setMaterialsFilterInput( $('#materials_filter') );
p.setReferencesList( $('#ref') );
p.setAtomPositions( $('#atompos') );
p.setLattice( $('#lattice') );
p.setRepetitionsInput( $('#nx'), $('#ny'), $('#nz') );
p.setModeSelectionInput( $('#kindex'), $('#nindex'), $('#modeselect') );
p.setModeWeightsToggle( $('#mode_weights_plot') );
p.setHeatmapPropertyDropdown( $('#heatmap_property') );
p.setHeatmapColorbarDiv( $('#heatmap_colorbar') );
p.setUpdateButton( $('#update') );
p.setFileInput( $('#file-input') );
p.setExportPOSCARButton($('#poscar'));
p.setExportXSFButton($('#xsf'));
p.setTitle($('#name'));

p.updateMenu();
p.getUrlVars({json: "data/localdb/graphene/data.json", name:"Graphene [1]"});

//set dom objects vibcrystal
v.setCameraDirectionButton($('#camerax'),'x');
v.setCameraDirectionButton($('#cameray'),'y');
v.setCameraDirectionButton($('#cameraz'),'z');
v.setCameraDirectionButton($('#cameraq'),'q');
v.setCameraDirectionButton($('#cameraqperp'), 'q-perp');

v.setDisplayCombo($('#displaystyle'));
v.setCellCheckbox($('#drawcell'));

$('input[name="appearance_radio"]').change(function() {
    let val = $('input[name="appearance_radio"]:checked').val();
    if (val === 'shading') {
        v.shading = true;
        v.lines = false;
    } else if (val === 'color') {
        v.shading = false;
        v.lines = false;
    }
    v.updatelocal(true);
});
v.setWebmButton($('#webmbutton'));
v.setGifButton($('#gifbutton'));
v.setArrowsCheckbox($('#drawvectors'));
v.setArrowsInput($('#vectors_amplitude_range'));
v.setSpeedInput($('#speed_range'));
v.setAmplitudeInput($('#amplitude_box'),$('#amplitude_range'));
v.setPlayPause($('#playpause'));
v.setAdvancedAppearanceControls(
    $('#appearance_atom_list'),
    $('#displaystyle'),
    $('#atom_color_input'),
    $('#arrow_color_input'),
    $('#bond_color_input'),
    $('#bond_color_by_atom_checkbox'),
    $('#atom_radius_input'),
    $('#bond_radius_input'),
    $('#arrow_radius_input'),
    $('#bond_rules_list'),
    $('#bond_add_atom_a'),
    $('#bond_add_atom_b'),
    $('#bond_add_cutoff_input'),
    $('#bond_add_button'),
    $('#appearance_reset_atom_button'),
    $('#appearance_reset_bonds_button'),
    $('#appearance_reset_vectors_button'),
);
v.setAppearanceUpdatedCallback(() => p.refreshAppearanceUI());

// Wire up the Symmetry Visualizer
const symViz = new SymmetryVisualizer(v);
symViz.bindDOM(
    $('#sym-animator-panel'),
    $('#sym-op-select'),
    $('#sym-slider-rot'),
    $('#sym-slider-trans'),
    $('#sym-slider-rot-container'),
    $('#sym-slider-trans-container'),
    $('#sym-slider-rot-label'),
    $('#sym-op-label'),
    $('#sym-animator-toggle'),
    $('#sym-show-ghost-atoms'),
    $('#sym-show-bonds'),
    $('#sym-show-planes'),
    $('#sym-autoplay')
);

// Setup Reference Crystal for Feature 2
const refV = new VibCrystal($('#sym-reference-viewer'));
refV.arrows = false;
symViz.bindReferenceDOM(
    refV,
    $('#sym-show-reference-btn'),
    $('#sym-reference-popup'),
    $('#sym-reference-close-btn'),
    $('#sym-reference-sync-btn'),
    $('#sym-reference-header')
);
// Keep refV in step with the main crystal, but build it only while its popup
// is open: an update made while it is hidden is remembered and applied when
// the popup is opened.
const refPopup = $('#sym-reference-popup');
let refPendingUpdate = null;   // phononweb of the last main update not yet applied to refV
const updateReference = (phononweb) => {
    refPendingUpdate = null;
    // Copy necessary properties and update
    refV.shading = v.shading;
    refV.lines = v.lines;
    refV.amplitude = 0; // static (set before update so the first frame is already static)
    refV.update(phononweb);
    symViz.createReferenceAxesAndPlanes();
};
const originalUpdate = v.update.bind(v);
v.update = function(phononweb) {
    originalUpdate(phononweb);
    if (refPopup.is(':visible')) updateReference(phononweb);
    else refPendingUpdate = phononweb;
};
// bound after bindReferenceDOM's handler, which shows the popup first
$('#sym-show-reference-btn').on('click', () => {
    if (refPendingUpdate && refPopup.is(':visible')) updateReference(refPendingUpdate);
});
// Deactivate symmetry animator when material changes
p.onMaterialChanged = () => symViz.onMaterialChanged();
// Auto-close symmetry reference viewer when q-point/mode is changed
p.onModeChanged = () => {
    if ($('#sym-reference-popup').is(':visible')) {
        $('#sym-reference-close-btn').click();
    }
};

// check if webgl is available
if ( ! Detector.webgl ) {
    Detector.addGetWebGLMessage();
}

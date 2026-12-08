/**
 * SymmetryVisualizer — Animates crystallographic symmetry operations
 * on the main VibCrystal viewer.
 *
 * Architecture:
 *   - Reads raw fractional symmetry operations from phonon.crystal_symmetries
 *   - Converts them to Cartesian space using the lattice vectors
 *   - Applies Gram-Schmidt to guarantee orthonormality (avoids NaN crashes)
 *   - Extracts axis + angle, uses SLERP for smooth rotation animation
 *   - Creates a semi-transparent "ghost" lattice as a visual reference
 *   - Drives the animation via a 0→1 slider value
 */

import * as THREE from 'three';
import * as mat from './mat.js';
import { createCellLineObject } from './viewergeometry.js';
import { mergeGeometries } from 'three/examples/jsm/utils/BufferGeometryUtils.js';
import {
    buildSymmetryOperator, diagonalizeInSubspace, orthonormalize, degenerateManifolds,
    toEigenvector, fromEigenvector, getAtomMasses, inner, mat3Mul, mat3Vec, mat3Inv,
    DEGENERACY_TOL_CM1, DEGENERACY_TOL_LOOSE_CM1, pamFromEigenvalue, screwTranslation
} from './phonon_physics.js';

/**
 * A set of arrows drawn as one InstancedMesh (one draw call for the whole set).
 * Geometry and placement match the former per-atom THREE.Group arrows:
 * the shaft is centred on the instance origin, the head sits on top of it,
 * the instance is scaled along y by the arrow length and rotated by `quat`.
 */
const SYM_ARROW_COLOR = 0xea580c;

class InstancedArrowSet {
    constructor(crystal, count, color, opacity, name) {
        let arrowGeometry = new THREE.CylinderGeometry(
            0,
            crystal.arrowHeadRadiusRatio * crystal.arrowRadius,
            crystal.arrowLength * crystal.arrowHeadLengthRatio,
            16, 1, true // openEnded to prevent overlapping caps in transparency
        );
        let axisGeometry = new THREE.CylinderGeometry(
            crystal.arrowRadius,
            crystal.arrowRadius,
            crystal.arrowLength,
            16, 1, true // openEnded to prevent overlapping caps in transparency
        );
        let headOffset = (crystal.arrowLength + crystal.arrowLength * crystal.arrowHeadLengthRatio) / 2;
        arrowGeometry.translate(0, headOffset, 0);
        let geometry = mergeGeometries([axisGeometry, arrowGeometry]);
        axisGeometry.dispose();
        arrowGeometry.dispose();

        let material = new THREE.MeshLambertMaterial({
            color: color,
            transparent: opacity < 1.0,
            opacity: opacity,
            depthWrite: opacity < 1.0 ? false : true,
            blending: THREE.NormalBlending
        });

        this.mesh = new THREE.InstancedMesh(geometry, material, Math.max(count, 1));
        this.mesh.name = name;
        this.mesh.instanceMatrix.setUsage(THREE.DynamicDrawUsage);
        this.mesh.frustumCulled = false;
        this.count = count;
        this.quats = [];
        this.dummy = new THREE.Object3D();
        for (let i = 0; i < this.mesh.count; i++) {
            this.quats.push(new THREE.Quaternion());
            this.hide(i);
        }
    }

    /** Place arrow i: centre position, orientation and length (y scale). */
    setArrow(i, position, quat, length) {
        if (i >= this.count) return;
        this.quats[i].copy(quat);
        this.setPositionAndLength(i, position, length);
    }

    /** Move/rescale arrow i keeping its last orientation. */
    setPositionAndLength(i, position, length) {
        if (i >= this.count) return;
        this.dummy.position.copy(position);
        this.dummy.quaternion.copy(this.quats[i]);
        this.dummy.scale.set(1, length, 1);
        this.dummy.updateMatrix();
        this.mesh.setMatrixAt(i, this.dummy.matrix);
    }

    /** Hide arrow i (zero length, as the per-object arrows used scale.y = 0). */
    hide(i) {
        this.dummy.position.set(0, 0, 0);
        this.dummy.quaternion.identity();
        this.dummy.scale.set(1, 0, 1);
        this.dummy.updateMatrix();
        this.mesh.setMatrixAt(i, this.dummy.matrix);
    }

    commit() {
        this.mesh.instanceMatrix.needsUpdate = true;
    }
}

/** Build one InstancedMesh holding a static list of transforms. */
function createStaticInstancedMesh(geometry, material, matrices, name) {
    let mesh = new THREE.InstancedMesh(geometry, material, matrices.length);
    for (let i = 0; i < matrices.length; i++) {
        mesh.setMatrixAt(i, matrices[i]);
    }
    mesh.instanceMatrix.needsUpdate = true;
    mesh.frustumCulled = false;
    mesh.name = name;
    return mesh;
}

export class SymmetryVisualizer {

    constructor(vibcrystal) {
        /** @type {VibCrystal} */
        this.crystal = vibcrystal;
        this.phonon = null;

        // State
        this.active = false;
        this.currentOpIndex = -1;
        this.sliderRotValue = 0.0;
        this.sliderTransValue = 0.0;
        // Two-step operations: 'both' parts together, or 'part1' / 'part2' alone
        this.stepMode = 'both';

        // Ghost lattice meshes (THREE objects added to scene)
        this.ghostMeshes = [];

        // Saved state to restore on deactivation
        this.savedAmplitude = 0;
        this.savedPaused = false;

        // Precomputed Cartesian operations
        this.cartesianOps = []; // [{ R_cart, t_cart, axis, angle, det, label }]

        // DOM references (set externally)
        this.dropdownEl = null;
        this.sliderRotEl = null;
        this.sliderTransEl = null;
        this.sliderRotContainer = null;
        this.sliderTransContainer = null;
        this.sliderRotLabel = null;
        this.panelEl = null;
        this.labelEl = null;
        this.toggleBtn = null;
        this.ghostAtomsCheckboxEl = null;
        this.bondsCheckboxEl = null;

        // Hook into structure updates (e.g. changing cell repetitions)
        this.crystal.onStructureRebuilt = () => this.refreshGhostLattice();
    }

    // ─────────────────────────────────────────────
    // DOM BINDING
    // ─────────────────────────────────────────────

    bindDOM(panelEl, dropdownEl, sliderRotEl, sliderTransEl, rotContainer, transContainer, rotLabel, labelEl, toggleBtn, ghostAtomsCheckboxEl, bondsCheckboxEl, planesCheckboxEl, autoplayCheckboxEl) {
        this.panelEl = panelEl;
        this.dropdownEl = dropdownEl;
        this.sliderRotEl = sliderRotEl;
        this.sliderTransEl = sliderTransEl;
        this.sliderRotContainer = rotContainer;
        this.sliderTransContainer = transContainer;
        this.sliderRotLabel = rotLabel;
        this.labelEl = labelEl;
        this.toggleBtn = toggleBtn;
        this.ghostAtomsCheckboxEl = ghostAtomsCheckboxEl;
        this.bondsCheckboxEl = bondsCheckboxEl;
        this.planesCheckboxEl = planesCheckboxEl;
        this.autoplayCheckboxEl = autoplayCheckboxEl;

        // Close and "look along axis" buttons inside the docked panel
        if (this.panelEl) {
            this.panelEl.find('[data-sym-close]').on('click', () => this.close());
            this.panelEl.on('keydown', (e) => {
                if (e.key === 'Escape' && this.active) {
                    e.preventDefault();
                    this.close();
                }
            });
            this.viewAxisBtn = this.panelEl.find('#sym-view-axis-btn');
            this.viewAxisBtn.on('click', () => this.viewAlongAxis());
            // Two-step operations (screw, glide, S_n): animate one part or both
            this.stepModeEl = this.panelEl.find('#sym-step-mode');
            this.stepModeEl.on('change', 'input[type=radio]', (e) => {
                this.stepMode = e.target.value;
                this.applyStepMode();
            });
            if (typeof ResizeObserver !== 'undefined') {
                new ResizeObserver(() => { if (this.active) this.layoutDock(); }).observe(this.panelEl.get(0));
            }
        }

        // Toggle button shows/hides the panel
        if (this.toggleBtn) {
            this.toggleBtn.on('click', () => {
                if (this.active) {
                    this.close();
                } else {
                    this.activate();
                    // the toggle is hidden while the viewer is open
                    if (this.active && this.dropdownEl) this.dropdownEl.trigger('focus');
                }
            });
        }

        // Dropdown: select a symmetry operation
        if (this.dropdownEl) {
            this.dropdownEl.on('change', () => {
                let idx = parseInt(this.dropdownEl.val(), 10);
                if (Number.isFinite(idx) && idx >= 0) {
                    this.selectOperation(idx);
                }
            });
        }

        // Sliders: animate the operation
        if (this.sliderRotEl) {
            // a single progress value drives the rotation (about the real
            // axis) and the intrinsic screw/glide translation together
            this.sliderRotEl.on('input', () => {
                let t = parseFloat(this.sliderRotEl.val()) / 100.0;
                this.setSliderValues(t, t);
            });
        }
        if (this.sliderTransEl) {
            this.sliderTransEl.on('input', () => {
                let t = parseFloat(this.sliderTransEl.val()) / 100.0;
                this.setSliderValues(this.sliderRotValue, t);
            });
        }
        
        // Checkbox: toggle ghost atoms (ghost bonds depend on it; the
        // arrows do not)
        if (this.ghostAtomsCheckboxEl) {
            this.ghostAtomsCheckboxEl.on('change', () => {
                let isChecked = this.ghostAtomsCheckboxEl.is(':checked');
                if (!isChecked && this.bondsCheckboxEl) {
                    this.savedBondsChecked = this.bondsCheckboxEl.is(':checked');
                    this.bondsCheckboxEl.prop('checked', false);
                    this.bondsCheckboxEl.prop('disabled', true);
                } else if (this.bondsCheckboxEl) {
                    this.bondsCheckboxEl.prop('disabled', false);
                    if (typeof this.savedBondsChecked === 'boolean') {
                        this.bondsCheckboxEl.prop('checked', this.savedBondsChecked);
                    }
                }
                this.refreshGhostLattice();
            });
        }

        // Checkbox: toggle ghost bonds
        if (this.bondsCheckboxEl) {
            this.bondsCheckboxEl.on('change', () => {
                this.refreshGhostBondsVisibility();
            });
        }

        // Checkbox: Cartesian axes (AxesHelper and XY/YZ/ZX grids)
        if (this.planesCheckboxEl) {
            this.planesCheckboxEl.on('change', () => {
                let isChecked = this.planesCheckboxEl.is(':checked');
                if (this.axesAndPlanesGroup) {
                    this.axesAndPlanesGroup.visible = isChecked;
                    this.crystal.needsRender = true;
                    this.crystal.startAnimationLoop();
                }
            });
        }

        // Checkbox: Autoplay
        if (this.autoplayCheckboxEl) {
            this.autoplayCheckboxEl.on('change', () => {
                if (this.autoplayCheckboxEl.is(':checked')) {
                    this.startAutoplay();
                } else {
                    this.stopAutoplay();
                }
                this.updatePlayLabel();
            });
        }
    }

    /** Visually hidden text of the play button: the action it performs. */
    updatePlayLabel() {
        if (!this.autoplayCheckboxEl) return;
        let playing = this.autoplayCheckboxEl.is(':checked');
        $(`label[for="${this.autoplayCheckboxEl.attr('id')}"] .sym-visually-hidden`).text(playing ? 'Pause' : 'Play');
    }

    bindReferenceDOM(refCrystal, showBtn, popupEl, closeBtn, syncBtn, headerEl) {
        this.refCrystal = refCrystal;
        this.refPopupEl = popupEl;
        this.refShowBtn = showBtn;
        this.refShowBtnLabel = showBtn ? showBtn.text() : '';

        if (showBtn) {
            showBtn.on('click', () => {
                if (!this.refPopupEl) return;
                
                if (this.refPopupEl.is(':visible')) {
                    this.refPopupEl.hide();
                    showBtn.text('Show Reference Crystal');
                } else {
                    this.refPopupEl.show();
                    showBtn.text('Hide Reference Crystal');
                    // trigger resize for the ref crystal to ensure canvas sizes correctly
                    if (this.refCrystal && this.refCrystal.onWindowResize) {
                        setTimeout(() => this.refCrystal.onWindowResize(), 10);
                    }
                }
            });
        }

        if (closeBtn) {
            closeBtn.on('click', () => {
                if (this.refPopupEl) {
                    this.refPopupEl.hide();
                    if (showBtn) showBtn.text('Show Reference Crystal');
                }
            });
        }

        if (syncBtn) {
            this.isCameraSynced = false;
            
            // Handlers for two-way sync to avoid infinite loop
            let isSyncing = false;
            
            let syncMainToRef = () => {
                if (!this.isCameraSynced || isSyncing) return;
                if (this.crystal && this.refCrystal && this.crystal.camera && this.refCrystal.camera) {
                    isSyncing = true;
                    this.refCrystal.camera.position.copy(this.crystal.camera.position);
                    this.refCrystal.camera.quaternion.copy(this.crystal.camera.quaternion);
                    this.refCrystal.camera.zoom = this.crystal.camera.zoom;
                    this.refCrystal.camera.updateProjectionMatrix();
                    if (this.crystal.controls && this.refCrystal.controls) {
                        this.refCrystal.controls.target.copy(this.crystal.controls.target);
                    }
                    this.refCrystal.needsRender = true;
                    this.refCrystal.startAnimationLoop();
                    isSyncing = false;
                }
            };
            
            let syncRefToMain = () => {
                if (!this.isCameraSynced || isSyncing) return;
                if (this.crystal && this.refCrystal && this.crystal.camera && this.refCrystal.camera) {
                    isSyncing = true;
                    this.crystal.camera.position.copy(this.refCrystal.camera.position);
                    this.crystal.camera.quaternion.copy(this.refCrystal.camera.quaternion);
                    this.crystal.camera.zoom = this.refCrystal.camera.zoom;
                    this.crystal.camera.updateProjectionMatrix();
                    if (this.crystal.controls && this.refCrystal.controls) {
                        this.crystal.controls.target.copy(this.refCrystal.controls.target);
                    }
                    this.crystal.needsRender = true;
                    this.crystal.startAnimationLoop();
                    isSyncing = false;
                }
            };

            syncBtn.on('click', () => {
                this.isCameraSynced = !this.isCameraSynced;
                if (this.isCameraSynced) {
                    syncBtn.css({ 'background': '#f59e0b', 'color': 'white' }); // Amber to show active
                    syncBtn.text('Unsync Camera');
                    
                    // Do an initial sync
                    syncMainToRef();
                    
                    // Attach listeners if controls exist
                    if (this.crystal && this.crystal.controls) {
                        this.crystal.controls.addEventListener('change', syncMainToRef);
                    }
                    if (this.refCrystal && this.refCrystal.controls) {
                        this.refCrystal.controls.addEventListener('change', syncRefToMain);
                    }
                } else {
                    syncBtn.css({ 'background': '#10b981', 'color': 'white' }); // Green for inactive
                    syncBtn.text('Sync Camera');
                    
                    // Remove listeners
                    if (this.crystal && this.crystal.controls) {
                        this.crystal.controls.removeEventListener('change', syncMainToRef);
                    }
                    if (this.refCrystal && this.refCrystal.controls) {
                        this.refCrystal.controls.removeEventListener('change', syncRefToMain);
                    }
                }
            });
        }

        // Custom drag logic for the popup window
        if (headerEl && popupEl) {
            let isDragging = false;
            let startX, startY, initialTop, initialLeft;

            headerEl.on('mousedown', (e) => {
                isDragging = true;
                startX = e.clientX;
                startY = e.clientY;
                let pos = popupEl.position();
                initialTop = pos.top;
                initialLeft = pos.left;
                // prevent selection
                e.preventDefault();
            });

            $(document).on('mousemove', (e) => {
                if (isDragging) {
                    let dx = e.clientX - startX;
                    let dy = e.clientY - startY;
                    popupEl.css({
                        top: initialTop + dy + 'px',
                        left: initialLeft + dx + 'px',
                        right: 'auto' // clear 'right' to respect 'left'
                    });
                }
            });

            $(document).on('mouseup', () => {
                isDragging = false;
            });
        }

        // Add ResizeObserver to update the Three.js canvas when the popup is resized
        if (popupEl && popupEl.length > 0) {
            try {
                const resizeObserver = new ResizeObserver(() => {
                    if (this.refCrystal && this.refCrystal.onWindowResize && popupEl.is(':visible')) {
                        this.refCrystal.onWindowResize();
                    }
                });
                resizeObserver.observe(popupEl[0]);
            } catch (e) {
                console.warn('ResizeObserver not supported in this browser.', e);
            }
        }
    }

    // ─────────────────────────────────────────────
    // ACTIVATION / DEACTIVATION
    // ─────────────────────────────────────────────

    activate() {
        if (!this.crystal || !this.crystal.phonon) return;
        this.phonon = this.crystal.phonon;

        if (!this.phonon.crystal_symmetries) {
            console.warn('SymmetryVisualizer: No crystal_symmetries available.');
            return;
        }

        this.active = true;
        this.crystal.symmetryAnimationActive = true;

        // Freeze phonon vibrations — snap the current phase so arrows show
        // the eigenvector direction at the exact moment symmetry was opened.
        this.savedAmplitude = this.crystal.amplitude;
        this.savedPaused = this.crystal.paused;
        this.crystal.symmetryPhaseSnap = this.crystal.time; // capture current phase
        this.crystal.amplitude = 0;
        this.crystal.paused = false; // Keep rendering but with 0 amplitude

        // Precompute Cartesian operations
        this.precomputeOperations();

        // Populate the dropdown
        this.populateDropdown();

        // Show UI panel
        if (this.panelEl) this.panelEl.show();
        if (this.toggleBtn) this.toggleBtn.hide();
        this.layoutDock();

        // Auto-select the first non-identity operation offered in the
        // dropdown (the little group of q), falling back to the identity
        let firstOp = this.cartesianOps.findIndex(op => op.label === 'E (Identity)');
        if (this.dropdownEl) {
            let options = this.dropdownEl[0].options;
            for (let i = 0; i < options.length; i++) {
                let val = parseInt(options[i].value, 10);
                if (val >= 0 && this.cartesianOps[val] && this.cartesianOps[val].label !== 'E (Identity)') {
                    firstOp = val;
                    break;
                }
            }
            if (firstOp >= 0) this.dropdownEl.val(firstOp);
        }
        if (firstOp < 0) firstOp = 0;
        this.selectOperation(firstOp);
        this.updatePlayLabel();

        // Add axes and planes
        this.createAxesAndPlanes();

        if (this.autoplayCheckboxEl && this.autoplayCheckboxEl.is(':checked')) {
            this.startAutoplay();
        }
    }

    deactivate() {
        this.active = false;
        this.currentOpIndex = -1;
        this.sliderRotValue = 0;
        this.sliderTransValue = 0;

        this.stopAutoplay();

        // Restore phonon vibrations
        this.crystal.symmetryAnimationActive = false;
        this.crystal.amplitude = this.savedAmplitude;
        this.crystal.paused = this.savedPaused;

        this.drawSymmetryElement(null); // removes and disposes the element glyphs

        // Remove ghost lattice
        this.removeGhostLattice();

        // Remove axes and planes
        this.removeAxesAndPlanes();

        // Reset atom positions to equilibrium
        this.resetAtomPositions();

        // Re-sync atoms, bonds and native arrows with the current vibration phase
        // (needed when the animation is paused, since render() then skips it)
        if (typeof this.crystal.updateDynamicTransforms === 'function') {
            this.crystal.updateDynamicTransforms();
        }

        // Hide UI panel and the reference crystal popup
        if (this.panelEl) this.panelEl.hide();
        if (this.toggleBtn) this.toggleBtn.show();
        if (this.refPopupEl && this.refPopupEl.is(':visible')) {
            this.refPopupEl.hide();
            if (this.refShowBtn) this.refShowBtn.text(this.refShowBtnLabel);
        }
        this.layoutDock();

        // Trigger a render
        this.crystal.needsRender = true;
        this.crystal.startAnimationLoop();
    }

    /** Close from the panel (button, Esc or toggle): focus returns to the toggle. */
    close() {
        this.deactivate();
        if (this.toggleBtn) this.toggleBtn.trigger('focus');
    }

    // ─────────────────────────────────────────────
    // CARTESIAN AXES (AxesHelper and XY/YZ/ZX grids)
    // ─────────────────────────────────────────────

    createAxesAndPlanes() {
        this.removeAxesAndPlanes();

        let maxDist = 5;
        if (this.crystal.atompos && this.crystal.atompos.length > 0) {
            for (let pos of this.crystal.atompos) {
                maxDist = Math.max(maxDist, pos.length());
            }
        }
        let size = maxDist * 2.5;

        // The physical crystallographic origin is at -geometricCenter in viewer space
        let origin = new THREE.Vector3().copy(this.crystal.geometricCenter).multiplyScalar(-1);

        this.axesAndPlanesGroup = new THREE.Group();
        this.axesAndPlanesGroup.position.copy(origin);

        // Axes (Red=X, Green=Y, Blue=Z)
        let axesHelper = new THREE.AxesHelper(size * 0.8);
        this.axesAndPlanesGroup.add(axesHelper);

        // Planes (XY, YZ, ZX)
        let createPlane = (color, rotX, rotY, rotZ) => {
            // Add grid helper on the plane
            let grid = new THREE.GridHelper(size, 50, color, color);
            grid.material.opacity = 0.12;
            grid.material.transparent = true;
            grid.rotation.set(rotX, rotY, rotZ);

            // GridHelper in Three.js is created on the XZ plane by default.
            // PlaneGeometry is created on the XY plane.
            // So we must rotate the grid by 90 degrees on X to match the plane coordinates.
            grid.rotateX(Math.PI / 2);

            this.axesAndPlanesGroup.add(grid);
        };

        // XY plane (blueish) - normal is Z
        createPlane(0x0000ff, 0, 0, 0);
        // YZ plane (reddish) - normal is X
        createPlane(0xff0000, 0, Math.PI/2, 0);
        // ZX plane (greenish) - normal is Y
        createPlane(0x00ff00, Math.PI/2, 0, 0);

        if (this.planesCheckboxEl && !this.planesCheckboxEl.is(':checked')) {
            this.axesAndPlanesGroup.visible = false;
        }

        this.crystal.scene.add(this.axesAndPlanesGroup);
    }

    removeAxesAndPlanes() {
        if (this.axesAndPlanesGroup) {
            this.crystal.scene.remove(this.axesAndPlanesGroup);
            this.axesAndPlanesGroup.traverse((child) => {
                if (child.geometry) child.geometry.dispose();
                if (child.material) child.material.dispose();
            });
            this.axesAndPlanesGroup = null;
        }
    }

    createReferenceAxesAndPlanes() {
        if (!this.refCrystal) return;

        // Remove old if any
        if (this.refAxesAndPlanesGroup) {
            this.refCrystal.scene.remove(this.refAxesAndPlanesGroup);
            this.refAxesAndPlanesGroup.traverse((child) => {
                if (child.geometry) child.geometry.dispose();
                if (child.material) child.material.dispose();
            });
        }

        let maxDist = 5;
        if (this.refCrystal.atompos && this.refCrystal.atompos.length > 0) {
            for (let pos of this.refCrystal.atompos) {
                maxDist = Math.max(maxDist, pos.length());
            }
        }
        let size = maxDist * 2.5;

        // Physical crystallographic origin
        let origin = new THREE.Vector3().copy(this.refCrystal.geometricCenter).multiplyScalar(-1);

        this.refAxesAndPlanesGroup = new THREE.Group();
        this.refAxesAndPlanesGroup.position.copy(origin);

        // Axes (Red=X, Green=Y, Blue=Z)
        let axesHelper = new THREE.AxesHelper(size * 0.8);
        this.refAxesAndPlanesGroup.add(axesHelper);

        let createPlane = (color, rotX, rotY, rotZ) => {
            let grid = new THREE.GridHelper(size, 50, color, color);
            grid.material.opacity = 0.12;
            grid.material.transparent = true;
            grid.rotation.set(rotX, rotY, rotZ);
            grid.rotateX(Math.PI / 2);
            this.refAxesAndPlanesGroup.add(grid);
        };

        // XY plane (blueish) - normal is Z
        createPlane(0x0000ff, 0, 0, 0);
        // YZ plane (reddish) - normal is X
        createPlane(0xff0000, 0, Math.PI/2, 0);
        // ZX plane (greenish) - normal is Y
        createPlane(0x00ff00, Math.PI/2, 0, 0);

        this.refCrystal.scene.add(this.refAxesAndPlanesGroup);
        this.refCrystal.needsRender = true;
        this.refCrystal.startAnimationLoop();
    }

    // ─────────────────────────────────────────────
    // AUTOPLAY ENGINE
    // ─────────────────────────────────────────────

    startAutoplay() {
        if (this.isAutoplaying) return;
        this.isAutoplaying = true;
        this.lastTime = performance.now();
        this.autoplayPhase = 0;
        this.autoplayLoop();
    }

    stopAutoplay() {
        this.isAutoplaying = false;
        if (this.autoplayFrameId) {
            cancelAnimationFrame(this.autoplayFrameId);
            this.autoplayFrameId = null;
        }
    }

    autoplayLoop() {
        if (!this.isAutoplaying || !this.active) return;

        let now = performance.now();
        let dt = (now - this.lastTime) / 1000.0;
        this.lastTime = now;

        // Speed: 0.5 per second (2s per animation phase)
        let speed = 0.5;
        this.autoplayPhase += speed * dt;

        let maxPhase = 1.0; // rotation and translation animate together

        // Add a 1 second pause (0.5 phase at speed 0.5) at the end of the animation
        if (this.autoplayPhase > maxPhase + 0.5) {
            this.autoplayPhase = 0;
        }

        let rotVal = this.autoplayPhase;
        let transVal = this.autoplayPhase;

        rotVal = Math.min(Math.max(rotVal, 0), 1);
        transVal = Math.min(Math.max(transVal, 0), 1);

        if (this.sliderRotEl) this.sliderRotEl.val(Math.round(rotVal * 100));
        if (this.sliderTransEl) this.sliderTransEl.val(Math.round(transVal * 100));
        
        this.setSliderValues(rotVal, transVal);

        this.autoplayFrameId = requestAnimationFrame(() => this.autoplayLoop());
    }

    // ─────────────────────────────────────────────
    // MATH ENGINE
    // ─────────────────────────────────────────────

    /**
     * Convert a fractional 3×3 rotation matrix R_frac to Cartesian space.
     * R_cart = L^T · R_frac · L^{-T}
     * where 'lat' has lattice vectors a, b, c as rows. So L^T is the matrix 
     * with lattice vectors as columns.
     */
    fractionalToCartesianRotation(R_frac, lat) {
        let L_T = mat.matrix_transpose(lat);
        let L_T_inv = mat.matrix_inverse(L_T);
        if (!L_T_inv) return null;
        let temp = mat.matrix_multiply(L_T, R_frac);
        return mat.matrix_multiply(temp, L_T_inv);
    }

    /**
     * Convert a fractional translation vector to Cartesian.
     * t_cart = L^T · t_frac  (since positions in Cartesian = frac · L)
     * Actually: r_cart = frac_coords · lat_matrix for row-vector convention.
     * So t_cart[i] = sum_j t_frac[j] * lat[j][i]
     */
    fractionalToCartesianTranslation(t_frac, lat) {
        let t_cart = [0, 0, 0];
        for (let i = 0; i < 3; i++) {
            for (let j = 0; j < 3; j++) {
                t_cart[i] += t_frac[j] * lat[j][i];
            }
        }
        return t_cart;
    }

    /**
     * Convert a Cartesian translation vector to fractional.
     */
    cartesianToFractionalTranslation(t_cart, lat) {
        let L_inv = mat.matrix_inverse(lat);
        if (!L_inv) return [0, 0, 0];
        let t_frac = [0, 0, 0];
        // Fractional = Cartesian * L^-1
        for (let i = 0; i < 3; i++) {
            for (let j = 0; j < 3; j++) {
                t_frac[i] += t_cart[j] * L_inv[j][i];
            }
        }
        return t_frac;
    }

    /**
     * Gram-Schmidt orthonormalization for a 3×3 matrix.
     * Guarantees R is a proper rotation (det=+1 orthogonal) or
     * improper rotation (det=-1) suitable for Three.js.
     */
    orthonormalize(M) {
        // Extract column vectors
        let u0 = [M[0][0], M[1][0], M[2][0]];
        let u1 = [M[0][1], M[1][1], M[2][1]];
        let u2 = [M[0][2], M[1][2], M[2][2]];

        // Normalize u0
        let n0 = Math.sqrt(u0[0]*u0[0] + u0[1]*u0[1] + u0[2]*u0[2]);
        if (n0 < 1e-12) return M; // degenerate
        u0 = [u0[0]/n0, u0[1]/n0, u0[2]/n0];

        // u1 = u1 - proj(u1, u0)
        let d10 = u1[0]*u0[0] + u1[1]*u0[1] + u1[2]*u0[2];
        u1 = [u1[0] - d10*u0[0], u1[1] - d10*u0[1], u1[2] - d10*u0[2]];
        let n1 = Math.sqrt(u1[0]*u1[0] + u1[1]*u1[1] + u1[2]*u1[2]);
        if (n1 < 1e-12) return M;
        u1 = [u1[0]/n1, u1[1]/n1, u1[2]/n1];

        // u2 = u0 × u1 (guarantees right-handed orthonormal frame)
        u2 = [
            u0[1]*u1[2] - u0[2]*u1[1],
            u0[2]*u1[0] - u0[0]*u1[2],
            u0[0]*u1[1] - u0[1]*u1[0]
        ];

        // Check if original determinant was negative (improper rotation)
        let detOrig = mat.matrix_determinant(M);
        if (detOrig < 0) {
            u2 = [-u2[0], -u2[1], -u2[2]];
        }

        // Reconstruct matrix from column vectors
        return [
            [u0[0], u1[0], u2[0]],
            [u0[1], u1[1], u2[1]],
            [u0[2], u1[2], u2[2]]
        ];
    }

    /**
     * Extract rotation axis and angle from a 3×3 proper rotation matrix.
     * For improper rotations (det=-1), extracts from -R.
     * Returns { axis: THREE.Vector3, angle: Number (radians), isImproper: Boolean }
     */
    extractAxisAngle(R_cart) {
        let detR = mat.matrix_determinant(R_cart);
        let isImproper = (detR < 0);

        // Work with proper part
        let M = isImproper ? mat.matrix_scale(R_cart, -1) : R_cart;

        let trace = M[0][0] + M[1][1] + M[2][2];
        let cosAngle = (trace - 1.0) / 2.0;
        cosAngle = Math.max(-1, Math.min(1, cosAngle)); // clamp

        let angle = Math.acos(cosAngle);

        let axis;
        if (Math.abs(angle) < 1e-8) {
            // Identity: no rotation. Pick arbitrary axis.
            axis = new THREE.Vector3(0, 0, 1);
            angle = 0;
        } else if (Math.abs(angle - Math.PI) < 1e-8) {
            // 180° rotation. Find axis from eigenvector of eigenvalue +1.
            // (M + I) has rank ≤ 2; find the largest diagonal and solve.
            let Mpi = [
                [M[0][0] + 1, M[0][1], M[0][2]],
                [M[1][0], M[1][1] + 1, M[1][2]],
                [M[2][0], M[2][1], M[2][2] + 1]
            ];
            // Use the row with the largest norm
            let best = 0;
            let bestNorm = 0;
            for (let i = 0; i < 3; i++) {
                let n = Mpi[i][0]*Mpi[i][0] + Mpi[i][1]*Mpi[i][1] + Mpi[i][2]*Mpi[i][2];
                if (n > bestNorm) { bestNorm = n; best = i; }
            }
            let v = Mpi[best];
            let vn = Math.sqrt(v[0]*v[0] + v[1]*v[1] + v[2]*v[2]);
            axis = new THREE.Vector3(v[0]/vn, v[1]/vn, v[2]/vn);
        } else {
            // General case: axis from skew-symmetric part
            let ax = M[2][1] - M[1][2];
            let ay = M[0][2] - M[2][0];
            let az = M[1][0] - M[0][1];
            let an = Math.sqrt(ax*ax + ay*ay + az*az);
            if (an < 1e-12) {
                axis = new THREE.Vector3(0, 0, 1);
            } else {
                axis = new THREE.Vector3(ax/an, ay/an, az/an);
            }
        }

        return { axis, angle, isImproper };
    }

    /**
     * Classify a symmetry operation and return a human-readable label.
     */
    /**
     * Seitz decomposition of {R|t} (Cartesian, crystal origin):
     *   order      smallest k with R^k = 1
     *   tIntrinsic (1/k) sum_j R^j t: the screw (along the axis) or glide (in
     *              the mirror plane) part, independent of the choice of origin
     *   pivot      a point p on the rotation axis / mirror plane / inversion
     *              centre, solving (1 - R) p = t - tIntrinsic
     * so that {R|t} x = R (x - p) + p + tIntrinsic.
     */
    seitzDecomposition(R_frac, R_cart, t_cart, lat) {
        let order = 1;
        let P = R_frac;
        while (order < 12) {
            let isId = P.every((row, i) => row.every((x, j) => Math.abs(x - (i === j ? 1 : 0)) < 1e-6));
            if (isId) break;
            P = mat3Mul(P, R_frac);
            order++;
        }
        // projector onto the fixed subspace of R: average over the cyclic group
        let proj = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
        let Rk = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        for (let k = 0; k < order; k++) {
            for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) proj[i][j] += Rk[i][j] / order;
            Rk = mat3Mul(R_cart, Rk);
        }
        let tPar = mat3Vec(proj, t_cart);
        let tParFrac = this.cartesianToFractionalTranslation(tPar, lat);
        let lattice = null;
        if (tParFrac.every(x => Math.abs(x - Math.round(x)) < 1e-4)) {
            // intrinsic part is a lattice vector: drop it (equivalent operation)
            lattice = tParFrac.map(Math.round);
            tPar = [0, 0, 0];
            tParFrac = [0, 0, 0];
        }
        let tRest = lattice
            ? t_cart.map((x, i) => x - this.fractionalToCartesianTranslation(lattice, lat)[i] - tPar[i])
            : t_cart.map((x, i) => x - tPar[i]);
        // (1 - R + proj) is invertible and maps the complement of the fixed space onto itself
        let M = [0, 1, 2].map(i => [0, 1, 2].map(j => (i === j ? 1 : 0) - R_cart[i][j] + proj[i][j]));
        let Minv = mat3Inv(M);
        let pivot = Minv ? mat3Vec(Minv, tRest) : [0, 0, 0];
        return { order, tPar, tParFrac, pivot, lattice };
    }

    formatFraction(x) {
        if (Math.abs(x) < 1e-6) return '0';
        for (let d = 1; d <= 12; d++) {
            let nmr = Math.round(x * d);
            if (Math.abs(x * d - nmr) < 1e-4) return d === 1 ? `${nmr}` : `${nmr}/${d}`;
        }
        return x.toFixed(3);
    }

    classifyOperation(R_frac, t_frac, axis) {
        let detR = Math.round(
            R_frac[0][0]*(R_frac[1][1]*R_frac[2][2] - R_frac[2][1]*R_frac[1][2]) -
            R_frac[0][1]*(R_frac[1][0]*R_frac[2][2] - R_frac[1][2]*R_frac[2][0]) +
            R_frac[0][2]*(R_frac[1][0]*R_frac[2][1] - R_frac[1][1]*R_frac[2][0])
        );
        let tr = Math.round(R_frac[0][0] + R_frac[1][1] + R_frac[2][2]);

        // Only the intrinsic (origin-independent) translation is shown:
        // a screw part for rotations, a glide part for mirrors. t_frac here is
        // that intrinsic part (see seitzDecomposition).
        let hasTranslation = (Math.abs(t_frac[0]) > 1e-6 ||
                              Math.abs(t_frac[1]) > 1e-6 ||
                              Math.abs(t_frac[2]) > 1e-6);
        let tVec = `(${t_frac.map(x => this.formatFraction(x)).join(', ')})`;
        let tLabel = '';
        if (hasTranslation) {
            tLabel = (detR === 1 ? ' screw ' : ' glide ') + tVec;
        }
        let axisFlipped = false;
        
        let formatAxis = (ax) => {
            if (!ax) return "";
            
            // Try to convert to fractional Miller indices
            let phonon = this.crystal ? this.crystal.phonon : null;
            if (phonon && phonon.lat) {
                let A = mat.matrix_transpose(phonon.lat);
                let A_inv = mat.matrix_inverse(A);
                if (A_inv) {
                    let u = A_inv[0][0]*ax.x + A_inv[0][1]*ax.y + A_inv[0][2]*ax.z;
                    let v = A_inv[1][0]*ax.x + A_inv[1][1]*ax.y + A_inv[1][2]*ax.z;
                    let w = A_inv[2][0]*ax.x + A_inv[2][1]*ax.y + A_inv[2][2]*ax.z;
                    let u_orig = u;
                    let v_orig = v;
                    let w_orig = w;
                    
                    let maxVal = Math.max(Math.abs(u), Math.abs(v), Math.abs(w));
                    if (maxVal > 1e-6) {
                        u /= maxVal;
                        v /= maxVal;
                        w /= maxVal;
                    }
                    
                    let bestMult = 1;
                    for (let m = 1; m <= 12; m++) {
                        let diff = Math.abs(u*m - Math.round(u*m)) + Math.abs(v*m - Math.round(v*m)) + Math.abs(w*m - Math.round(w*m));
                        if (diff < 1e-4) {
                            bestMult = m;
                            break;
                        }
                    }
                    
                    let iu = Math.round(u * bestMult);
                    let iv = Math.round(v * bestMult);
                    let iw = Math.round(w * bestMult);
                    
                    // Check if the lattice is hexagonal/trigonal
                    let isHex = false;
                    let lat = phonon.lat;
                    if (lat) {
                        let a = Math.sqrt(lat[0][0]*lat[0][0] + lat[0][1]*lat[0][1] + lat[0][2]*lat[0][2]);
                        let b = Math.sqrt(lat[1][0]*lat[1][0] + lat[1][1]*lat[1][1] + lat[1][2]*lat[1][2]);
                        let dot = lat[0][0]*lat[1][0] + lat[0][1]*lat[1][1] + lat[0][2]*lat[1][2];
                        let gamma = Math.acos(dot / (a*b)) * 180 / Math.PI;
                        // Hexagonal: a=b, gamma=120 or 60, and c perpendicular to a and b
                        // (without the last condition an fcc primitive cell would qualify)
                        let c3 = lat[2];
                        let cPerp = Math.abs(lat[0][0]*c3[0] + lat[0][1]*c3[1] + lat[0][2]*c3[2]) < 1e-3 * a * Math.hypot(...c3) &&
                                    Math.abs(lat[1][0]*c3[0] + lat[1][1]*c3[1] + lat[1][2]*c3[2]) < 1e-3 * b * Math.hypot(...c3);
                        if (cPerp && Math.abs(a - b) < 1e-3 && (Math.abs(gamma - 120) < 1e-3 || Math.abs(gamma - 60) < 1e-3)) {
                            isHex = true;
                        }
                    }
                    
                    if (isHex) {
                        let U = (2*u_orig - v_orig)/3;
                        let V = (2*v_orig - u_orig)/3;
                        let T = -(U + V);
                        let W = w_orig;
                        
                        let maxValHex = Math.max(Math.abs(U), Math.abs(V), Math.abs(T), Math.abs(W));
                        if (maxValHex > 1e-6) {
                            U /= maxValHex; V /= maxValHex; T /= maxValHex; W /= maxValHex;
                        }
                        
                        let bestMultHex = 1;
                        for (let m = 1; m <= 12; m++) {
                            let diff = Math.abs(U*m - Math.round(U*m)) + Math.abs(V*m - Math.round(V*m)) + Math.abs(T*m - Math.round(T*m)) + Math.abs(W*m - Math.round(W*m));
                            if (diff < 1e-4) { bestMultHex = m; break; }
                        }
                        let iU = Math.round(U * bestMultHex);
                        let iV = Math.round(V * bestMultHex);
                        let iT = Math.round(T * bestMultHex);
                        let iW = Math.round(W * bestMultHex);
                        
                        if (iU < 0 || (iU === 0 && iV < 0) || (iU === 0 && iV === 0 && iT < 0) || (iU === 0 && iV === 0 && iT === 0 && iW < 0)) {
                            iU = -iU; iV = -iV; iT = -iT; iW = -iW;
                            axisFlipped = true;
                        }
                        return `[${iU} ${iV} ${iT} ${iW}]`;
                    }
                    
                    // Standardize sign: first non-zero should be positive
                    if (iu < 0 || (iu === 0 && iv < 0) || (iu === 0 && iv === 0 && iw < 0)) {
                        iu = -iu; iv = -iv; iw = -iw;
                        axisFlipped = true;
                    }
                    
                    // Formatting negative numbers with an overline would be nice, but standard minus is fine
                    return `[${iu} ${iv} ${iw}]`;
                }
            }

            // Fallback to Cartesian
            let x = Math.abs(ax.x) < 1e-4 ? 0 : ax.x;
            let y = Math.abs(ax.y) < 1e-4 ? 0 : ax.y;
            let z = Math.abs(ax.z) < 1e-4 ? 0 : ax.z;
            return `[${x.toFixed(2)}, ${y.toFixed(2)}, ${z.toFixed(2)}]`;
        };
        let axLabel = axis ? ` ∥ ${formatAxis(axis)}` : '';
        let perpLabel = axis ? ` ⟂ ${formatAxis(axis)}` : '';
        // rotation sense (counter-clockwise = +) about the axis as printed
        let sense = axisFlipped ? '⁻' : '⁺';

        if (detR === 1) {
            if (tr === 3)  return hasTranslation ? 'Translation ' + tVec : 'E (Identity)';
            if (tr === -1) return 'C₂ (180°)' + axLabel + tLabel;
            if (tr === 0)  return `C₃${sense} (${axisFlipped ? -120 : 120}°)` + axLabel + tLabel;
            if (tr === 1)  return `C₄${sense} (${axisFlipped ? -90 : 90}°)` + axLabel + tLabel;
            if (tr === 2)  return `C₆${sense} (${axisFlipped ? -60 : 60}°)` + axLabel + tLabel;
        } else if (detR === -1) {
            if (tr === -3) return 'i (Inversion)';
            if (tr === 1)  return 'σ (Mirror)' + perpLabel + tLabel;
            if (tr === -2) return `S₃${sense}` + axLabel;
            if (tr === -1) return `S₄${sense}` + axLabel;
            if (tr === 0)  return `S₆${sense}` + axLabel;
        }
        return 'Unknown operation';
    }

    // ─────────────────────────────────────────────
    // PRECOMPUTATION
    // ─────────────────────────────────────────────

    precomputeOperations() {
        let rots = this.phonon.crystal_symmetries.rotations;
        let trans = this.phonon.crystal_symmetries.translations;
        let lat = this.phonon.lat;

        // Calculate the exact mathematical center of the drawn supercell
        let centerCart = new THREE.Vector3(0, 0, 0);
        if (this.crystal.atoms && this.crystal.atoms.length > 0) {
            let box = new THREE.Box3();
            for (let atom of this.crystal.atoms) {
                box.expandByPoint(new THREE.Vector3(atom[1], atom[2], atom[3]));
            }
            box.getCenter(centerCart);
        }
        let centerFrac = this.cartesianToFractionalTranslation([centerCart.x, centerCart.y, centerCart.z], lat);

        this.cartesianOps = [];

        for (let i = 0; i < rots.length; i++) {
            let R_frac = rots[i];
            let t_frac = trans[i];

            // We use the pure crystallographic symmetry without trying to
            // re-center it on the supercell, as that breaks the mapping to the
            // true periodic replicas and ghost lattice.
            let t_frac_shifted = [t_frac[0], t_frac[1], t_frac[2]];

            // Convert to Cartesian
            let R_cart = this.fractionalToCartesianRotation(R_frac, lat);
            if (!R_cart) continue;

            // Orthonormalize to prevent numerical drift
            R_cart = this.orthonormalize(R_cart);

            let t_cart = this.fractionalToCartesianTranslation(t_frac_shifted, lat);

            // Extract axis and angle
            let { axis, angle, isImproper } = this.extractAxisAngle(R_cart);

            // Seitz decomposition: intrinsic screw/glide part and element location
            let seitz = this.seitzDecomposition(R_frac, R_cart, t_cart, lat);
            if (seitz.lattice) {
                // use the equivalent operation {R | t - L} without the lattice translation
                t_frac = t_frac.map((x, k) => x - seitz.lattice[k]);
                t_cart = this.fractionalToCartesianTranslation(t_frac, lat);
            }

            // Human-readable label (intrinsic translation only)
            let label = this.classifyOperation(R_frac, seitz.tParFrac, axis);

            // Rotoinversion S_n: R = -C(axis, angle) = sigma_h C(axis, angle - pi),
            // with sigma_h the reflection through the plane perpendicular to the axis
            let rotoAngle = label.startsWith('S') ? angle - Math.PI : 0;

            this.cartesianOps.push({
                R_frac,
                t_frac,
                R_cart,
                t_cart,
                axis,
                angle,
                isImproper,
                rotoAngle,
                label,
                order: seitz.order,
                t_intrinsic: seitz.tPar,
                pivot: seitz.pivot,
                index: i
            });
        }
    }

    // ─────────────────────────────────────────────
    // DROPDOWN POPULATION
    // ─────────────────────────────────────────────

    populateDropdown() {
        if (!this.dropdownEl) return;
        this.dropdownEl.empty();

        let q_cart = null;
        let lat = null;
        if (this.crystal && this.crystal.phononweb && this.crystal.phononweb.phonon) {
            let k_idx = this.crystal.phononweb.k;
            if (this.crystal.phononweb.phonon.kpoints && this.crystal.phononweb.phonon.kpoints[k_idx]) {
                let q = this.crystal.phononweb.phonon.kpoints[k_idx];
                lat = this.crystal.phononweb.phonon.lat;
                
                // Calculate reciprocal lattice vectors b1, b2, b3 without 2pi factor
                // b_i dot a_j = delta_ij
                let a1 = lat[0], a2 = lat[1], a3 = lat[2];
                let b1 = mat.vec_cross(a2, a3);
                let b2 = mat.vec_cross(a3, a1);
                let b3 = mat.vec_cross(a1, a2);
                let v = mat.vec_dot(a1, b1);
                b1 = mat.vec_scale(b1, 1/v);
                b2 = mat.vec_scale(b2, 1/v);
                b3 = mat.vec_scale(b3, 1/v);
                
                // Cartesian q
                q_cart = [
                    q[0]*b1[0] + q[1]*b2[0] + q[2]*b3[0],
                    q[0]*b1[1] + q[1]*b2[1] + q[2]*b3[1],
                    q[0]*b1[2] + q[1]*b2[2] + q[2]*b3[2]
                ];
            }
        }

        let validOpsCount = 0;

        // Group operations by type for a cleaner UI
        for (let i = 0; i < this.cartesianOps.length; i++) {
            let op = this.cartesianOps[i];
            if (op.label === 'E (Identity)') continue; // Skip identity operation
            
            if (q_cart && lat) {
                // The correct little group condition in fractional space:
                // A symmetry operation R (integer matrix in direct-lattice basis) acts on
                // a q-vector in fractional reciprocal coordinates as q → R^{-T} q.
                // The operation is in the little group iff R^{-T} q - q is an integer vector
                // (i.e., a reciprocal lattice vector G).
                let q = this.crystal.phononweb.phonon.kpoints[this.crystal.phononweb.k];
                let R = op.R_frac;
                let R_inv = mat.matrix_inverse(R);
                if (!R_inv) continue;
                let Rinv_T = mat.matrix_transpose(R_inv);

                let Rq = [
                    Rinv_T[0][0]*q[0] + Rinv_T[0][1]*q[1] + Rinv_T[0][2]*q[2],
                    Rinv_T[1][0]*q[0] + Rinv_T[1][1]*q[1] + Rinv_T[1][2]*q[2],
                    Rinv_T[2][0]*q[0] + Rinv_T[2][1]*q[1] + Rinv_T[2][2]*q[2]
                ];
                let dq = [Rq[0] - q[0], Rq[1] - q[1], Rq[2] - q[2]];

                let isInteger = (val) => Math.abs(val - Math.round(val)) < 1e-4;
                if (!isInteger(dq[0]) || !isInteger(dq[1]) || !isInteger(dq[2])) {
                    continue; // Skip operations not in the little group
                }
            }
            
            validOpsCount++;

            let displayLabel = `${op.label}`;
            this.dropdownEl.append(`<option value="${i}">${displayLabel}</option>`);
        }
        
        if (validOpsCount === 0) {
            this.dropdownEl.append(`<option value="-1">No applicable operations for this mode</option>`);
        }
    }

    // ─────────────────────────────────────────────
    // OPERATION SELECTION & ANIMATION
    // ─────────────────────────────────────────────

    selectOperation(idx) {
        if (idx < 0 || idx >= this.cartesianOps.length) return;
        this.currentOpIndex = idx;
        let op = this.cartesianOps[idx];
        if (!op) return;

        // Reset autoplay phase if active
        if (this.isAutoplaying) {
            this.autoplayPhase = 0;
        }

        // Reset sliders
        this.sliderRotValue = 0;
        this.sliderTransValue = 0;
        if (this.sliderRotEl) this.sliderRotEl.val(0);
        if (this.sliderTransEl) this.sliderTransEl.val(0);

        if (this.viewAxisBtn) {
            let hasAxis = op.angle > 1e-4 || (op.isImproper && !op.label.startsWith('i'));
            this.viewAxisBtn.prop('disabled', !hasAxis);
            let viewLabel = op.label.startsWith('σ') ? 'Look along the mirror normal' : 'Look along the rotation axis';
            this.viewAxisBtn.attr({ title: viewLabel, 'aria-label': viewLabel });
        }

        // a new operation starts with both parts animated together
        this.stepMode = 'both';
        this.syncStepControl(op);

        // Create ghost lattice
        this.currentLambda = null;
        this.removeGhostLattice();
        this.createGhostLattice();

        // Set atoms and main arrows to equilibrium (t=0)
        this.applyInterpolatedOperation(op, 0, 0);
        this.updateProgressText();

        this.refreshGhostBondsVisibility();
        this.drawSymmetryElement(op);
        this.updateEigenvalueLabel();

        this.crystal.needsRender = true;
        this.crystal.startAnimationLoop();
    }

    refreshGhostLattice() {
        if (!this.active) return;

        // Always ensure axes/planes are created/restored in case scene was cleared by vibcrystal.updatelocal
        this.createAxesAndPlanes();

        this.precomputeOperations();
        this.populateDropdown();
        
        let validOps = [];
        if (this.dropdownEl) {
            // Need to handle standard DOM element or jQuery depending on what dropdownEl is
            let options = this.dropdownEl[0].options;
            for (let i = 0; i < options.length; i++) {
                let val = parseInt(options[i].value, 10);
                if (val >= 0) validOps.push(val);
            }
        }

        if (validOps.length > 0 && !validOps.includes(this.currentOpIndex)) {
            this.currentOpIndex = validOps[0];
        } else if (validOps.length === 0) {
            this.currentOpIndex = -1;
        }

        if (this.dropdownEl && this.currentOpIndex >= 0) {
            this.dropdownEl.val(this.currentOpIndex);
        }

        if (this.currentOpIndex >= 0) {
            this.currentLambda = null;
            this.createGhostLattice();
            let op = this.cartesianOps[this.currentOpIndex];
            if (op) {
                this.syncStepControl(op);
                this.applyInterpolatedOperation(op, ...this.stepProgress());
                this.drawSymmetryElement(op);
                this.updateEigenvalueLabel();
            }
        } else {
            this.removeGhostLattice();
        }

        this.refreshGhostBondsVisibility();
        this.crystal.needsRender = true;
        this.crystal.startAnimationLoop();
    }

    /**
     * Ghost bonds follow their checkbox. The final ghosts (atoms, bonds and
     * lambda-weighted arrows) belong to the full operation and are hidden
     * while only one part of a two-step operation is animated.
     */
    refreshGhostBondsVisibility() {
        if (!this.ghostMeshes) return;
        let show = this.bondsCheckboxEl ? this.bondsCheckboxEl.is(':checked') : true;
        let partOnly = this.isPartOnly();
        for (let mesh of this.ghostMeshes) {
            let isFinal = mesh.userData.final === true;
            if (mesh.name === 'symmetry-ghost-bond') {
                mesh.visible = show && !(isFinal && partOnly);
            } else if (isFinal) {
                mesh.visible = !partOnly;
            }
        }
        this.crystal.needsRender = true;
        this.crystal.startAnimationLoop();
    }

    setSliderValues(tRot, tTrans) {
        this.sliderRotValue = Math.max(0, Math.min(1, tRot));
        this.sliderTransValue = Math.max(0, Math.min(1, tTrans));
        if (this.currentOpIndex < 0) return;

        let op = this.cartesianOps[this.currentOpIndex];
        this.applyInterpolatedOperation(op, ...this.stepProgress());
        this.updateProgressText();

        this.crystal.needsRender = true;
        this.crystal.startAnimationLoop();
    }

    // ─────────────────────────────────────────────
    // TWO-STEP OPERATIONS (screw, glide, rotoinversion)
    // ─────────────────────────────────────────────

    /**
     * The two parts of a two-step operation, or null for single-step ones:
     *   screw axis     rotation, then the intrinsic translation t
     *   glide plane    mirror, then the intrinsic translation t
     *   rotoinversion  S_n = sigma_h C(rotoAngle): rotation, then the reflection
     *                  through the plane perpendicular to the axis
     */
    twoStepParts(op) {
        if (!op) return null;
        let ti = op.t_intrinsic || [0, 0, 0];
        let hasT = Math.hypot(ti[0], ti[1], ti[2]) > 1e-4;
        if (op.label.startsWith('S') && Math.abs(op.rotoAngle) > 1e-4) {
            let n = Math.round(2 * Math.PI / Math.abs(op.rotoAngle));
            let sub = String(n).replace(/\d/g, (d) => '₀₁₂₃₄₅₆₇₈₉'[d]);
            return { kind: 'rotoinversion', part1: 'C' + sub, part2: 'σₕ' };
        }
        if (op.label.startsWith('σ') && hasT) return { kind: 'glide', part1: 'σ', part2: 't' };
        if (!op.isImproper && op.angle > 1e-4 && hasT) {
            return { kind: 'screw', part1: op.label.split(' ')[0], part2: 't' };
        }
        return null;
    }

    /** True while one part of a two-step operation is animated on its own. */
    isPartOnly() {
        let op = this.cartesianOps && this.cartesianOps[this.currentOpIndex];
        return this.stepMode !== 'both' && !!this.twoStepParts(op);
    }

    /**
     * Progress of the two parts for the current slider value and mode:
     * [rotation or mirror part, translation or (for S_n) reflection part].
     */
    stepProgress() {
        let a = this.sliderRotValue || 0, b = this.sliderTransValue || 0;
        if (!this.isPartOnly()) return [a, b];
        return this.stepMode === 'part1' ? [a, 0] : [0, b];
    }

    /** Show the part selector for two-step operations, named after their parts. */
    syncStepControl(op) {
        let parts = this.twoStepParts(op);
        if (!parts) this.stepMode = 'both';
        let el = this.stepModeEl;
        if (!el || !el.length) return;
        el.prop('hidden', !parts);
        if (parts) {
            el.find('[data-sym-part="part1"]').text(parts.part1);
            el.find('[data-sym-part="part2"]').text(parts.part2);
        }
        el.find(`input[value="${this.stepMode}"]`).prop('checked', true);
    }

    applyStepMode() {
        this.refreshGhostBondsVisibility();
        let op = this.cartesianOps && this.cartesianOps[this.currentOpIndex];
        if (!op) return;
        this.applyInterpolatedOperation(op, ...this.stepProgress());
        this.updateProgressText();
        this.updateEigenvalueLabel();
        this.crystal.needsRender = true;
        this.crystal.startAnimationLoop();
    }

    /**
     * Move the atoms and arrows part of the way through `op`.
     * tRot drives the linear part (rotation, mirror or inversion; for a
     * rotoinversion only its rotation C(rotoAngle)), tTrans the intrinsic
     * screw/glide translation (for a rotoinversion: the reflection sigma_h).
     * A rotoinversion follows a continuous path: rotate by tRot * rotoAngle
     * about the axis and scale the component along the axis by 1 - 2 tTrans.
     */
    applyInterpolatedOperation(op, tRot, tTrans) {
        if (!this.crystal.atomobjects || !this.crystal.atompos) return;

        let nAtoms = this.crystal.atomobjects.length;
        let center = this.crystal.geometricCenter;

        let quat_full = new THREE.Quaternion();
        let isRoto = !!this.twoStepParts(op) && op.label.startsWith('S');
        let rotoAxis = op.axis.clone().normalize();
        let reflScale = 1 - 2 * tTrans;

        if (!op.isImproper) {
            let quat_target = new THREE.Quaternion();
            quat_target.setFromAxisAngle(op.axis, op.angle);
            let quat_identity = new THREE.Quaternion();
            quat_full.slerpQuaternions(quat_identity, quat_target, tRot);
        } else if (isRoto) {
            quat_full.setFromAxisAngle(rotoAxis, tRot * op.rotoAngle);
        }
        // linear part of the interpolated rotoinversion
        let applyRoto = (v) => {
            v.applyQuaternion(quat_full);
            v.addScaledVector(rotoAxis, (reflScale - 1) * v.dot(rotoAxis));
        };

        for (let i = 0; i < nAtoms; i++) {
            let eqPos = this.crystal.atompos[i];
            let newPos = new THREE.Vector3();

            // 1. Shift to true crystallographic space (where origin is 0,0,0),
            //    relative to a point on the symmetry element
            let pivot = new THREE.Vector3(op.pivot[0], op.pivot[1], op.pivot[2]);
            let truePos = new THREE.Vector3().copy(eqPos).add(center).sub(pivot);

            if (isRoto) {
                applyRoto(truePos);
            } else if (op.isImproper) {
                // Linear interpolation for mirrors and inversion (the point
                // moves straight through the element)
                let rx = truePos.x, ry = truePos.y, rz = truePos.z;
                let R = op.R_cart;
                
                let targetX = R[0][0]*rx + R[0][1]*ry + R[0][2]*rz;
                let targetY = R[1][0]*rx + R[1][1]*ry + R[1][2]*rz;
                let targetZ = R[2][0]*rx + R[2][1]*ry + R[2][2]*rz;

                truePos.set(
                    rx + tRot * (targetX - rx),
                    ry + tRot * (targetY - ry),
                    rz + tRot * (targetZ - rz)
                );
            } else {
                truePos.applyQuaternion(quat_full);
            }

            // 2. Shift back to screen space
            newPos.copy(truePos).add(pivot).sub(center);

            // 3. Apply the intrinsic (screw / glide) translation
            if (!isRoto) {
                let tx = op.t_intrinsic[0], ty = op.t_intrinsic[1], tz = op.t_intrinsic[2];
                newPos.x += tTrans * tx;
                newPos.y += tTrans * ty;
                newPos.z += tTrans * tz;
            }

            // Update atom position
            this.crystal.atomobjects[i].position.copy(newPos);

            // Update InstancedMesh matrix
            let atomInstance = this.crystal.atomInstanceRefs[i];
            if (atomInstance) {
                this.crystal.instanceDummy.position.copy(newPos);
                this.crystal.instanceDummy.quaternion.set(0, 0, 0, 1);
                this.crystal.instanceDummy.scale.set(1, 1, 1);
                this.crystal.instanceDummy.updateMatrix();
                atomInstance.mesh.setMatrixAt(atomInstance.instanceId, this.crystal.instanceDummy.matrix);
            }

            // Update main moving arrow if exists
            let shownComponents = this.currentAdaptedComponents || this.crystal.vibrationComponents;
            if (this.mainArrows && this.crystal.arrows && shownComponents && shownComponents[i]) {
                // the same (symmetry-adapted) mode is used for the moving
                // arrows and for both sets of ghost arrows
                let vibrations = shownComponents[i];
                let snapTime = (typeof this.crystal.symmetryPhaseSnap === 'number') ? this.crystal.symmetryPhaseSnap : 0;
                let snapAngle = snapTime * 2.0 * Math.PI;
                // time dependence exp(-i w t), as in VibCrystal.getPhaseFactors
                let snapRe = Math.cos(snapAngle);
                let snapIm = -Math.sin(snapAngle);
                // the final ghost shows lambda * u_j: if the mode is an
                // eigenvector of the operation, the moved arrow R u_i lands on it
                let lam = this.currentLambda ? this.currentLambda.value : [1, 0];
                let ghostRe = snapRe * lam[0] - snapIm * lam[1];
                let ghostIm = snapRe * lam[1] + snapIm * lam[0];

                let vx = snapRe * vibrations[0][0] - snapIm * vibrations[0][1];
                let vy = snapRe * vibrations[1][0] - snapIm * vibrations[1][1];
                let vz = snapRe * vibrations[2][0] - snapIm * vibrations[2][1];

                let v_orig = new THREE.Vector3(vx, vy, vz);
                let v_interp = new THREE.Vector3();

                if (isRoto) {
                    v_interp.copy(v_orig);
                    applyRoto(v_interp);
                } else if (op.isImproper) {
                    let R = op.R_cart;
                    let targetVx = R[0][0]*vx + R[0][1]*vy + R[0][2]*vz;
                    let targetVy = R[1][0]*vx + R[1][1]*vy + R[1][2]*vz;
                    let targetVz = R[2][0]*vx + R[2][1]*vy + R[2][2]*vz;
                    v_interp.set(
                        vx + tRot * (targetVx - vx),
                        vy + tRot * (targetVy - vy),
                        vz + tRot * (targetVz - vz)
                    );
                } else {
                    v_interp.copy(v_orig).applyQuaternion(quat_full);
                }

                let vlength = v_interp.length();
                if (vlength > 1e-10) {
                    let halfVisual = vlength * this.crystal.arrowScale * 0.5;
                    let nx = v_interp.x / vlength;
                    let ny = v_interp.y / vlength;
                    let nz = v_interp.z / vlength;
                    
                    let arrowQuat = new THREE.Quaternion().setFromUnitVectors(new THREE.Vector3(0,1,0), v_interp.normalize());
                    this.mainArrows.setArrow(i, new THREE.Vector3(
                        newPos.x + nx * halfVisual,
                        newPos.y + ny * halfVisual,
                        newPos.z + nz * halfVisual
                    ), arrowQuat, vlength * this.crystal.arrowScale);
                } else {
                    this.mainArrows.hide(i);
                }

                // Update ghost arrows position offset and scale dynamically if arrow scale changes
                let origLength = v_orig.length();
                let origHalfVisual = origLength * this.crystal.arrowScale * 0.5;
                if (origLength > 1e-10) {
                    let nxO = v_orig.x / origLength;
                    let nyO = v_orig.y / origLength;
                    let nzO = v_orig.z / origLength;
                    
                    if (this.initialGhostArrows) {
                        this.initialGhostArrows.setPositionAndLength(i, new THREE.Vector3(
                            eqPos.x + nxO * origHalfVisual,
                            eqPos.y + nyO * origHalfVisual,
                            eqPos.z + nzO * origHalfVisual
                        ), origLength * this.crystal.arrowScale);
                    }
                } else {
                    if (this.initialGhostArrows) this.initialGhostArrows.hide(i);
                }

                if (this.finalGhostArrows) {
                    let j = (this.currentMapping && this.currentMapping[i] !== undefined) ? this.currentMapping[i] : undefined;
                    
                    let vibrations_j = j !== undefined ? shownComponents[j] : null;
                    let vx_j = 0, vy_j = 0, vz_j = 0;
                    if (vibrations_j) {
                        vx_j = ghostRe * vibrations_j[0][0] - ghostIm * vibrations_j[0][1];
                        vy_j = ghostRe * vibrations_j[1][0] - ghostIm * vibrations_j[1][1];
                        vz_j = ghostRe * vibrations_j[2][0] - ghostIm * vibrations_j[2][1];
                    }
                    let v_j = new THREE.Vector3(vx_j, vy_j, vz_j);
                    let vlength_j = v_j.length();
                    
                    if (vlength_j > 1e-10) {
                        let nx_j = vx_j / vlength_j;
                        let ny_j = vy_j / vlength_j;
                        let nz_j = vz_j / vlength_j;
                        let halfVisual_j = vlength_j * this.crystal.arrowScale * 0.5;

                        // finalPos was already calculated, but we must re-calculate it to set position correctly
                        let truePos = new THREE.Vector3().copy(eqPos).add(center);
                        let R = op.R_cart;
                        let t = op.t_cart;
                        let targetX = R[0][0]*truePos.x + R[0][1]*truePos.y + R[0][2]*truePos.z + t[0];
                        let targetY = R[1][0]*truePos.x + R[1][1]*truePos.y + R[1][2]*truePos.z + t[1];
                        let targetZ = R[2][0]*truePos.x + R[2][1]*truePos.y + R[2][2]*truePos.z + t[2];
                        let finalPos = new THREE.Vector3(targetX, targetY, targetZ).sub(center);
                        
                        this.finalGhostArrows.setPositionAndLength(i, new THREE.Vector3(
                            finalPos.x + nx_j * halfVisual_j,
                            finalPos.y + ny_j * halfVisual_j,
                            finalPos.z + nz_j * halfVisual_j
                        ), vlength_j * this.crystal.arrowScale);
                    } else {
                        this.finalGhostArrows.hide(i);
                    }
                }
            }
        }

        // Mark all instanced meshes as needing update
        for (let i = 0; i < this.crystal.atommeshes.length; i++) {
            this.crystal.atommeshes[i].instanceMatrix.needsUpdate = true;
        }
        for (let set of [this.mainArrows, this.initialGhostArrows, this.finalGhostArrows]) {
            if (set) set.commit();
        }

        // Update bonds
        this.updateBondsForCurrentPositions();
    }

    /**
     * Reset all atom positions back to their equilibrium positions.
     */
    resetAtomPositions() {
        if (!this.crystal.atomobjects || !this.crystal.atompos) return;

        for (let i = 0; i < this.crystal.atomobjects.length; i++) {
            let eqPos = this.crystal.atompos[i];
            this.crystal.atomobjects[i].position.copy(eqPos);

            let atomInstance = this.crystal.atomInstanceRefs[i];
            if (atomInstance) {
                this.crystal.instanceDummy.position.copy(eqPos);
                this.crystal.instanceDummy.quaternion.set(0, 0, 0, 1);
                this.crystal.instanceDummy.scale.set(1, 1, 1);
                this.crystal.instanceDummy.updateMatrix();
                atomInstance.mesh.setMatrixAt(atomInstance.instanceId, this.crystal.instanceDummy.matrix);
            }
        }

        for (let i = 0; i < this.crystal.atommeshes.length; i++) {
            this.crystal.atommeshes[i].instanceMatrix.needsUpdate = true;
        }

        this.updateBondsForCurrentPositions();
    }

    /**
     * Recalculate bond positions based on current atom positions.
     * Uses the same bond-update logic as VibCrystal.render().
     */
    updateBondsForCurrentPositions() {
        if (!this.crystal.bonds) return;

        for (let i = 0; i < this.crystal.bonds.length; i++) {
            let bond = this.crystal.bonds[i];
            let a = bond.a; // THREE.Vector3 reference (points to atom.position)
            let b = bond.b;

            // Compute midpoint and direction
            let midpoint = new THREE.Vector3().addVectors(a, b).multiplyScalar(0.5);
            let direction = new THREE.Vector3().subVectors(b, a);
            let lengthNow = direction.length();
            direction.normalize();

            // Quaternion to orient the cylinder
            let quaternion = new THREE.Quaternion();
            let yAxis = new THREE.Vector3(0, 1, 0);
            quaternion.setFromUnitVectors(yAxis, direction);

            if (this.crystal.bondColorByAtom && this.crystal.bondmesh) {
                // Per-atom colours: one instanced mesh, instance 2*i is the half
                // next to atom a and 2*i+1 the half next to atom b.
                let offset = direction.clone().multiplyScalar(lengthNow * 0.25);
                this.crystal.instanceDummy.quaternion.copy(quaternion);
                this.crystal.instanceDummy.scale.set(1, lengthNow * 0.5, 1);

                this.crystal.instanceDummy.position.copy(midpoint).sub(offset);
                this.crystal.instanceDummy.updateMatrix();
                this.crystal.bondmesh.setMatrixAt(2 * i, this.crystal.instanceDummy.matrix);

                this.crystal.instanceDummy.position.copy(midpoint).add(offset);
                this.crystal.instanceDummy.updateMatrix();
                this.crystal.bondmesh.setMatrixAt(2 * i + 1, this.crystal.instanceDummy.matrix);
            } else if (this.crystal.bondmesh) {
                this.crystal.instanceDummy.position.copy(midpoint);
                this.crystal.instanceDummy.quaternion.copy(quaternion);
                this.crystal.instanceDummy.scale.set(1, lengthNow, 1);
                this.crystal.instanceDummy.updateMatrix();
                this.crystal.bondmesh.setMatrixAt(i, this.crystal.instanceDummy.matrix);
            }
        }

        // Mark bond meshes as needing update
        if (this.crystal.bondmeshes && this.crystal.bondmeshes.length) {
            for (let i = 0; i < this.crystal.bondmeshes.length; i++) {
                this.crystal.bondmeshes[i].instanceMatrix.needsUpdate = true;
            }
        } else if (this.crystal.bondmesh) {
            this.crystal.bondmesh.instanceMatrix.needsUpdate = true;
        }
    }

    // ─────────────────────────────────────────────
    // VISUALIZE SYMMETRY ELEMENTS (Bonus Idea)
    // ─────────────────────────────────────────────

    /**
     * The panel is docked under the 3D view: shrink the canvas container by
     * the panel height so the panel never covers the crystal.
     */
    layoutDock() {
        let container = this.crystal && this.crystal.container;
        if (!container || !container.css) return;
        let h = (this.active && this.panelEl && this.panelEl.is(':visible')) ? Math.ceil(this.panelEl.outerHeight()) : 0;
        if (this.dockHeight === h) return;
        this.dockHeight = h;
        container.css('height', h ? `calc(100% - ${h}px)` : '');
        if (typeof this.crystal.onWindowResize === 'function') this.crystal.onWindowResize();
        this.crystal.needsRender = true;
        this.crystal.startAnimationLoop();
    }

    /** Point the camera along the axis (or mirror normal) of the selected operation. */
    viewAlongAxis() {
        let op = this.cartesianOps && this.cartesianOps[this.currentOpIndex];
        let cam = this.crystal.camera;
        if (!op || !cam || !op.axis) return;
        let axis = op.axis.clone().normalize();
        let dist = cam.position.length() || this.crystal.cameraDistance || 300;
        cam.position.copy(axis).multiplyScalar(dist);
        cam.up.set(0, 0, 1);
        if (Math.abs(axis.z) > 0.9) cam.up.set(0, 1, 0);
        cam.lookAt(0, 0, 0);
        this.crystal.needsRender = true;
        this.crystal.startAnimationLoop();
    }

    /**
     * Text next to the progress slider: how far the operation has been
     * applied, with signed angles (rotation sense about the axis as labelled).
     * For two-step operations it follows the selected part(s).
     */
    updateProgressText() {
        let el = this.sliderRotLabel;
        let op = this.cartesianOps && this.cartesianOps[this.currentOpIndex];
        if (!el || !el.length || !op) return;
        let [a, b] = this.stepProgress();
        let ti = op.t_intrinsic || [0, 0, 0];
        let shift = Math.hypot(ti[0], ti[1], ti[2]);
        let num = (x) => (x < 0 ? '−' : '') + Math.abs(x);
        // the label prints the axis with a sign convention; ⁻ means the
        // rotation is negative about that printed axis
        let sense = op.label.includes('⁻') ? -1 : 1;
        let rotText = (t, rad) => {
            let full = sense * Math.round(rad * 180 / Math.PI);
            return `${num(Math.round(t * full))}° of ${num(full)}°`;
        };
        let shiftText = (t) => `${(t * shift).toFixed(2)} of ${shift.toFixed(2)} Å`;
        let pct = (t) => `${Math.round(t * 100)}%`;

        let first, second = null;
        if (op.label.startsWith('E')) {
            first = 'Identity';
        } else if (op.label.startsWith('Translation')) {
            first = `Shift ${shiftText(a)}`;
        } else if (op.label.startsWith('i')) {
            first = `Inversion ${pct(a)}`;
        } else if (op.label.startsWith('σ')) {
            first = `Reflection ${pct(a)}`;
            if (shift > 1e-4) second = shiftText(b);
        } else if (op.isImproper) {
            first = rotText(a, op.rotoAngle);
            second = `σₕ ${pct(b)}`;
        } else {
            first = rotText(a, op.angle);
            if (shift > 1e-4) second = shiftText(b);
        }
        let text;
        if (this.isPartOnly()) {
            text = this.stepMode === 'part1' ? first : second;
        } else {
            text = second ? `${first} + ${second}` : first;
        }
        el.text(text);
    }

    /**
     * Readout under the slider: the operation and how the selected mode
     * transforms under it (D(g) e = lambda e).
     */
    updateEigenvalueLabel() {
        if (!this.labelEl || this.currentOpIndex < 0) return;
        let op = this.cartesianOps[this.currentOpIndex];
        if (!op) return;
        if (!this.currentLambda) this.getAdaptedVibrationComponents(op);
        let dl = this.labelEl.get(0);
        if (!dl) return;
        dl.replaceChildren();
        let row = (term, value, cls) => {
            let dt = document.createElement('dt');
            dt.textContent = term;
            let dd = document.createElement('dd');
            dd.textContent = value;
            if (cls) dd.className = cls;
            dl.append(dt, dd);
        };
        let note = (text) => {
            let dd = document.createElement('dd');
            dd.className = 'sym-note';
            dd.textContent = text;
            dl.append(dd);
        };
        // Always the same rows (with — when undefined) and one note line,
        // so the panel height, and with it the canvas, stays put.
        // lambda, its phase and the PAM always refer to the full operation.
        let L = this.currentLambda;
        let noteText = '';
        if (L) {
            let [re, im] = L.value;
            let fmt = (x) => (x < 0 ? '−' : '') + Math.abs(x).toFixed(2);
            row('Mode eigenvalue λ', `${fmt(re)} ${im < 0 ? '−' : '+'} ${Math.abs(im).toFixed(2)}i`);
            row('Phase of λ', `${Math.round(L.phase * 180 / Math.PI)}°`);
            if (L.pam && L.pam.integer !== null) {
                row('Pseudo-angular momentum', `m = ${L.pam.integer} (mod ${L.order})`, 'sym-pam');
            } else {
                row('Pseudo-angular momentum', '—');
            }
            if (L.degeneracy > 1) {
                noteText = `Showing the symmetry-adapted combination of ${L.degeneracy} degenerate modes.`;
            }
        } else {
            row('Mode eigenvalue λ', '—');
            row('Phase of λ', '—');
            row('Pseudo-angular momentum', '—');
            // The dropdown lists only the little group of q, so the operator
            // exists; lambda is missing only when D(g) maps the mode partly
            // outside its degenerate manifold (leakage above tolerance).
            noteText = 'λ is undefined here: the operation mixes this mode with bands more than 1 cm⁻¹ away (near-degeneracy or numerical noise).';
        }
        if (this.isPartOnly()) {
            noteText = 'One part alone is not a symmetry; choose Both to compare with λ.';
        }
        note(noteText);
        this.layoutDock();
    }

    /**
     * Draw the symmetry element of `op` with the usual crystallographic
     * glyphs, through its real location (op.pivot):
     *  rotation axis: line + n-gon marker + arc showing the sense and angle
     *  screw axis:    line + n-gon marker + helix with the screw pitch
     *  rotoinversion: line + n-gon marker with a centre dot + arc
     *  mirror:        framed plane; glide adds an arrow along the glide vector
     *  inversion:     centre point with a ring
     *  translation:   arrow
     * Drawn on top of the crystal so it stays visible behind atoms.
     */
    drawSymmetryElement(op) {
        if (this.symElementMesh) {
            this.crystal.scene.remove(this.symElementMesh);
            this.symElementMesh.traverse((o) => {
                if (o.geometry) o.geometry.dispose();
                if (o.material) o.material.dispose();
            });
            this.symElementMesh = null;
        }
        if (!op || op.label === 'E (Identity)') return;

        let extent = 5;
        for (let p of (this.crystal.atompos || [])) extent = Math.max(extent, p.length());

        const COLORS = { rotation: 0xc026d3, mirror: 0x0891b2, inversion: 0xd97706, translation: 0x16a34a };
        let mat = (color, opacity = 0.95) => new THREE.MeshBasicMaterial({
            color, transparent: true, opacity, depthTest: false, depthWrite: false, side: THREE.DoubleSide
        });
        let group = new THREE.Group();
        group.renderOrder = 999;
        let pv = op.pivot || [0, 0, 0];
        group.position.set(pv[0], pv[1], pv[2]).sub(this.crystal.geometricCenter);

        let up = new THREE.Vector3(0, 1, 0);
        let axis = op.axis ? op.axis.clone().normalize() : new THREE.Vector3(0, 0, 1);
        // unit vector perpendicular to the axis
        let perp = new THREE.Vector3().crossVectors(axis, Math.abs(axis.z) < 0.9 ? new THREE.Vector3(0, 0, 1) : new THREE.Vector3(1, 0, 0)).normalize();
        let perp2 = new THREE.Vector3().crossVectors(axis, perp).normalize();

        let add = (mesh) => { mesh.renderOrder = 999; group.add(mesh); return mesh; };
        let rod = (from, to, radius, material) => {
            let dir = new THREE.Vector3().subVectors(to, from);
            let len = dir.length();
            let m = add(new THREE.Mesh(new THREE.CylinderGeometry(radius, radius, len, 12, 1, true), material));
            m.position.copy(from).addScaledVector(dir, 0.5);
            m.quaternion.setFromUnitVectors(up, dir.normalize());
            return m;
        };
        let arrowHead = (tip, dir, material, size = 0.22) => {
            let m = add(new THREE.Mesh(new THREE.ConeGeometry(size * 0.6, size * 1.6, 16), material));
            m.quaternion.setFromUnitVectors(up, dir.clone().normalize());
            m.position.copy(tip).addScaledVector(dir.clone().normalize(), -size * 0.8);
            return m;
        };
        let arrow = (from, vec, material) => {
            let to = from.clone().add(vec);
            rod(from, to.clone().addScaledVector(vec.clone().normalize(), -0.3), 0.035, material);
            arrowHead(to, vec, material);
        };
        let polygonMarker = (n, material, radius = 0.4) => {
            let geom = n === 2
                ? new THREE.CircleGeometry(radius, 32).scale(1, 0.5, 1)    // lens for 2-fold
                : new THREE.CircleGeometry(radius, Math.max(n, 3));
            let m = add(new THREE.Mesh(geom, material));
            m.quaternion.setFromUnitVectors(new THREE.Vector3(0, 0, 1), axis);
            return m;
        };
        let curveTube = (points, material, radius = 0.05) => {
            let curve = new THREE.CatmullRomCurve3(points);
            add(new THREE.Mesh(new THREE.TubeGeometry(curve, Math.max(16, points.length * 2), radius, 8, false), material));
            let a = points[points.length - 2], b = points[points.length - 1];
            arrowHead(b, new THREE.Vector3().subVectors(b, a), material, 0.3);
        };
        let pointOnCircle = (r, phi, h = 0) => new THREE.Vector3()
            .addScaledVector(perp, r * Math.cos(phi)).addScaledVector(perp2, r * Math.sin(phi)).addScaledVector(axis, h);

        let ti = new THREE.Vector3(...(op.t_intrinsic || [0, 0, 0]));
        let isMirror = op.label.startsWith('σ');
        let isInversion = op.label.startsWith('i');
        let isTranslation = op.label.startsWith('Translation');

        if (isTranslation) {
            arrow(new THREE.Vector3(), ti, mat(COLORS.translation));
        } else if (isInversion) {
            let m = mat(COLORS.inversion);
            add(new THREE.Mesh(new THREE.SphereGeometry(0.14, 20, 14), m));
            let ring = add(new THREE.Mesh(new THREE.TorusGeometry(0.3, 0.03, 8, 40), m));
            if (this.crystal.camera) ring.quaternion.copy(this.crystal.camera.quaternion);
        } else if (isMirror) {
            let normal = axis;
            let size = 2 * extent;
            let fill = add(new THREE.Mesh(new THREE.PlaneGeometry(size, size), mat(COLORS.mirror, 0.12)));
            fill.quaternion.setFromUnitVectors(new THREE.Vector3(0, 0, 1), normal);
            let frame = add(new THREE.LineSegments(new THREE.EdgesGeometry(new THREE.PlaneGeometry(size, size)),
                new THREE.LineBasicMaterial({ color: COLORS.mirror, transparent: true, opacity: 0.9, depthTest: false })));
            frame.quaternion.copy(fill.quaternion);
            if (ti.length() > 1e-4) arrow(new THREE.Vector3(), ti, mat(COLORS.mirror));
        } else {
            // proper rotation / screw / rotoinversion
            let m = mat(COLORS.rotation);
            let half = extent * 1.1;
            rod(axis.clone().multiplyScalar(-half), axis.clone().multiplyScalar(half), 0.035, m);
            let n = op.order || Math.round(2 * Math.PI / Math.max(op.angle, 1e-3));
            let nFold = op.isImproper ? Math.round(2 * Math.PI / Math.max(op.angle, 1e-3)) : n;
            polygonMarker(nFold, mat(COLORS.rotation, 0.85));
            if (op.isImproper) {
                add(new THREE.Mesh(new THREE.SphereGeometry(0.09, 16, 12), mat(0xffffff, 1)));
            }
            let r = 1.25;
            let pts = [];
            if (!op.isImproper && ti.length() > 1e-4) {
                // helix: one full turn, advancing |t_intrinsic| per rotation step
                let pitch = ti.length() * (2 * Math.PI / op.angle) * Math.sign(ti.dot(axis) || 1);
                let steps = 64;
                for (let k = 0; k <= steps; k++) {
                    let phi = 2 * Math.PI * k / steps;
                    pts.push(pointOnCircle(r, phi, pitch * (k / steps - 0.5)));
                }
            } else {
                // arc over the rotation angle, in the rotation sense about +axis
                let steps = 32;
                for (let k = 0; k <= steps; k++) pts.push(pointOnCircle(r, op.angle * k / steps));
            }
            curveTube(pts, m);
        }

        this.symElementMesh = group;
        this.crystal.scene.add(group);
        this.crystal.needsRender = true;
    }

    // ─────────────────────────────────────────────
    // DEGENERATE BAND ADAPTATION (D-matrix)
    // ─────────────────────────────────────────────

    /**
     * For degenerate bands, build the representation matrix D for the selected
     * symmetry operation, project it into the degenerate subspace, diagonalize,
     * and return symmetry-adapted (circularly polarized) vibration components.
     *
     * Returns adapted vibrationComponents array, or the original if no
     * adaptation is needed.
     */
    getAdaptedVibrationComponents(op) {
        /*
        Symmetry-adapt the selected mode for the operation `op` using the
        shared kernel (phonon_physics.js): inside its degenerate manifold, take
        the eigenvector of D(op) closest to the selected mode, and record its
        eigenvalue lambda in this.currentLambda (null if op is not a symmetry
        of q, or if D does not map the manifold onto itself).
        Returns supercell vibration components for that vector.
        */
        this.currentLambda = null;
        let phonon = this.crystal.phonon;
        let phononweb = this.crystal.phononweb;
        if (!phonon || !phononweb || !phonon.vec || !phonon.eigenvalues) {
            return this.crystal.vibrationComponents;
        }

        let k = phononweb.k;
        let n = phononweb.n;
        if (!phonon.eigenvalues[k] || !phonon.vec[k]) return this.crystal.vibrationComponents;

        let natoms = phonon.natoms;
        let q = phonon.kpoints[k];
        let masses = getAtomMasses(phonon);
        let isDisplacement = phonon.vector_convention === 'displacement';
        let symOp = buildSymmetryOperator(phonon, op.R_frac, op.t_frac, q, !!phonon.addatomphase);
        if (!symOp) return this.crystal.vibrationComponents;

        let selected = toEigenvector(phonon.vec[k][n], masses, isDisplacement);
        let result = null;
        for (let tol of [DEGENERACY_TOL_CM1, DEGENERACY_TOL_LOOSE_CM1]) {
            let manifold = degenerateManifolds(phonon.eigenvalues[k], tol).find(g => g.includes(n));
            let basis = orthonormalize(manifold.map(b => toEigenvector(phonon.vec[k][b], masses, isDisplacement)));
            if (basis.length !== manifold.length) continue;
            let r = diagonalizeInSubspace(basis, symOp);
            result = { ...r, manifold };
            if (r.leakage <= 0.05) break;
        }
        if (!result || result.leakage > 0.05) return this.crystal.vibrationComponents;

        let bestIdx = 0, bestOverlap = -1;
        result.vectors.forEach((v, idx) => {
            let o = inner(v, selected);
            let ov = o[0] * o[0] + o[1] * o[1];
            if (ov > bestOverlap) { bestOverlap = ov; bestIdx = idx; }
        });
        let lam = result.eigenvalues[bestIdx];
        let phi = Math.atan2(lam[1], lam[0]);
        let pam = null;
        if (!op.isImproper && op.order > 1) {
            // proper rotation or screw: the eigenvalue gives the pseudo-angular momentum
            pam = pamFromEigenvalue(lam, q, screwTranslation(op.R_frac, op.t_frac, op.order), op.order);
        }
        this.currentLambda = { value: lam, phase: phi, pam, order: op.order, degeneracy: result.manifold.length };

        // keep the global phase of the selected mode, so that a mode which is
        // already an eigenvector of the operation is drawn unchanged
        let v = result.vectors[bestIdx];
        let o = inner(v, selected);
        let on = Math.hypot(o[0], o[1]);
        if (on > 1e-12) {
            let cr = o[0] / on, ci = o[1] / on;
            for (let x = 0; x < v.length; x += 2) {
                let re = v[x] * cr - v[x + 1] * ci, im = v[x] * ci + v[x + 1] * cr;
                v[x] = re; v[x + 1] = im;
            }
        }
        let adaptedPrim = fromEigenvector(v, masses, isDisplacement);

        // Rebuild full vibrationComponents for the supercell using the adapted vector
        // (replicate the same logic as getVibrations in phononwebpage.js)
        let kpt = phonon.kpoints[k];
        let nx = phononweb.nx || 1;
        let ny = phononweb.ny || 1;
        let nz = phononweb.nz || 1;
        let nx_int = parseInt(nx);
        let ny_int = parseInt(ny);
        let nz_int = parseInt(nz);
        let ix_start = -Math.floor(nx_int / 2);
        let iy_start = -Math.floor(ny_int / 2);
        let iz_start = -Math.floor(nz_int / 2);

        let adaptedComponents = [];

        for (let ix = ix_start; ix < ix_start + nx_int; ix++) {
            for (let iy = iy_start; iy < iy_start + ny_int; iy++) {
                for (let iz = iz_start; iz < iz_start + nz_int; iz++) {
                    for (let a = 0; a < natoms; a++) {
                        let atom_phase = 0;
                        if (phonon.addatomphase) {
                            atom_phase = mat.vec_dot(kpt, phonon.atom_pos_red[a]);
                        }
                        let sprod = mat.vec_dot(kpt, [ix, iy, iz]) + atom_phase;
                        let angle = sprod * 2.0 * Math.PI;
                        let phase_re = Math.cos(angle);
                        let phase_im = Math.sin(angle);

                        let comp = [];
                        for (let d = 0; d < 3; d++) {
                            let v_re = adaptedPrim[a][d][0];
                            let v_im = adaptedPrim[a][d][1];
                            // (v) * phase
                            let out_re = v_re * phase_re - v_im * phase_im;
                            let out_im = v_re * phase_im + v_im * phase_re;
                            comp.push([out_re, out_im]);
                        }
                        adaptedComponents.push(comp);
                    }
                }
            }
        }

        return adaptedComponents;
    }

    /**
     * Compute the atom permutation map for a given symmetry operation.
     * Returns an array `mapping` where `mapping[i] = j`, meaning atom `i`
     * maps to atom `j` under the operation `R * r_i + t`.
     * If the atom maps outside the visible supercell bounds, it returns undefined.
     */
    getAtomMapping(op) {
        if (!this.crystal.atompos || !this.crystal.atomobjects) return null;
        
        let mapping = [];
        let R = op.R_cart;
        let t = op.t_cart;
        let center = this.crystal.geometricCenter;
        let pos = this.crystal.atompos;
        
        for (let i = 0; i < pos.length; i++) {
            let truePos = new THREE.Vector3().copy(pos[i]).add(center);
            
            // R * r_i + t
            let rx = R[0][0]*truePos.x + R[0][1]*truePos.y + R[0][2]*truePos.z + t[0];
            let ry = R[1][0]*truePos.x + R[1][1]*truePos.y + R[1][2]*truePos.z + t[1];
            let rz = R[2][0]*truePos.x + R[2][1]*truePos.y + R[2][2]*truePos.z + t[2];
            
            let match_j = undefined;
            let minDist = 1e9;
            
            for (let j = 0; j < pos.length; j++) {
                if (this.crystal.atomobjects[i].atom_number !== this.crystal.atomobjects[j].atom_number) continue;
                
                let targetPos = new THREE.Vector3().copy(pos[j]).add(center);
                let dx = rx - targetPos.x;
                let dy = ry - targetPos.y;
                let dz = rz - targetPos.z;
                
                let dist = dx*dx + dy*dy + dz*dz;
                if (dist < minDist) {
                    minDist = dist;
                    match_j = j;
                }
            }
            
            // If the atom lands outside the drawn supercell bounds, minDist will be large.
            // We use a tolerance of 1e-2 Angstroms squared.
            if (minDist < 1e-2) {
                mapping[i] = match_j;
            } else {
                mapping[i] = undefined;
            }
        }
        return mapping;
    }

    /**
     * Create semi-transparent "ghost" copies of all atoms at their
     * equilibrium positions as a visual reference.
     */
    createGhostLattice() {
        if (!this.crystal.atomobjects || !this.crystal.atompos) return;
        
        this.removeGhostLattice();

        // The checkbox toggles the ghost atoms (and their bonds) only: the
        // moving arrows and both sets of ghost arrows are always drawn.
        let showGhostAtoms = !this.ghostAtomsCheckboxEl || this.ghostAtomsCheckboxEl.is(':checked');

        if (this.currentOpIndex < 0) return;
        let op = this.cartesianOps[this.currentOpIndex];
        let R = op.R_cart;
        let t = op.t_cart;
        let center = this.crystal.geometricCenter;

        let sphereGeom = new THREE.SphereGeometry(0.3, 16, 12);

        // 1. Ghost Atoms at final positions
        let snapTime = (typeof this.crystal.symmetryPhaseSnap === 'number') ? this.crystal.symmetryPhaseSnap : 0;
        let snapAngle = snapTime * 2.0 * Math.PI;
        let snapRe = Math.cos(snapAngle);
        let snapIm = -Math.sin(snapAngle); // exp(-i w t)
        let vec_y = new THREE.Vector3(0, 1, 0);

        let nAtoms = this.crystal.atompos.length;
        let withArrows = !!(this.crystal.arrows && this.crystal.vibrationComponents);

        // All arrows of one kind are drawn as a single instanced mesh.
        this.mainArrows = null;
        this.initialGhostArrows = null;
        this.finalGhostArrows = null;
        if (withArrows) {
            // MAIN moving arrow (same color as original native arrows);
            // its position and rotation are set in applyInterpolatedOperation
            // High-contrast colours while the viewer is open: moving arrows in
            // a saturated orange, the target (final) ghosts in the same hue so
            // a match reads as one arrow, the starting ghosts in neutral slate.
            this.mainArrows = new InstancedArrowSet(this.crystal, nAtoms, SYM_ARROW_COLOR, 1.0, 'symmetry-main-arrows');
            this.initialGhostArrows = new InstancedArrowSet(this.crystal, nAtoms, 0x334155, 0.3, 'symmetry-ghost-arrow-initial');
            this.finalGhostArrows = new InstancedArrowSet(this.crystal, nAtoms, SYM_ARROW_COLOR, 0.35, 'symmetry-ghost-arrow-final');
            this.finalGhostArrows.mesh.userData.final = true;
        }

        this.currentMapping = this.getAtomMapping(op);
        
        // SYMMETRY ADAPTATION
        // Compute D-matrix adapted vibrations for the target positions.
        this.currentAdaptedComponents = this.getAdaptedVibrationComponents(op);
        let shownComponents = this.currentAdaptedComponents || this.crystal.vibrationComponents;
        let lam = this.currentLambda ? this.currentLambda.value : [1, 0];
        let ghostRe = snapRe * lam[0] - snapIm * lam[1];
        let ghostIm = snapRe * lam[1] + snapIm * lam[0];

        // Ghost atom transforms, grouped by atom type (one instanced mesh per type).
        let ghostAtomMatrices = new Map(); // atomNumber -> { initial: [], final: [] }
        let dummy = new THREE.Object3D();

        for (let i = 0; i < nAtoms; i++) {
            let eqPos = this.crystal.atompos[i];
            let atomNumber = this.crystal.atomobjects[i].atom_number;

            if (!ghostAtomMatrices.has(atomNumber)) {
                ghostAtomMatrices.set(atomNumber, { initial: [], final: [] });
            }
            let group = ghostAtomMatrices.get(atomNumber);

            // --- INITIAL GHOST ATOM ---
            group.initial.push(new THREE.Matrix4().makeTranslation(eqPos.x, eqPos.y, eqPos.z));

            // --- FINAL GHOST ATOM ---
            let truePos = new THREE.Vector3().copy(eqPos).add(center);
            let targetX = R[0][0]*truePos.x + R[0][1]*truePos.y + R[0][2]*truePos.z + t[0];
            let targetY = R[1][0]*truePos.x + R[1][1]*truePos.y + R[1][2]*truePos.z + t[1];
            let targetZ = R[2][0]*truePos.x + R[2][1]*truePos.y + R[2][2]*truePos.z + t[2];
            let finalPos = new THREE.Vector3(targetX, targetY, targetZ).sub(center);
            group.final.push(new THREE.Matrix4().makeTranslation(finalPos.x, finalPos.y, finalPos.z));

            // Add arrows if enabled
            if (withArrows && shownComponents[i]) {
                let vibrations = shownComponents[i];
                let vx = snapRe * vibrations[0][0] - snapIm * vibrations[0][1];
                let vy = snapRe * vibrations[1][0] - snapIm * vibrations[1][1];
                let vz = snapRe * vibrations[2][0] - snapIm * vibrations[2][1];

                let v = new THREE.Vector3(vx, vy, vz);
                let vlength = v.length(); // normalized (effAmp=1)
                let halfVisual = vlength * this.crystal.arrowScale * 0.5;

                // INITIAL GHOST ARROW
                if (vlength > 1e-10) {
                    let nx = vx / vlength;
                    let ny = vy / vlength;
                    let nz = vz / vlength;
                    let quat = new THREE.Quaternion().setFromUnitVectors(vec_y, v.normalize());
                    this.initialGhostArrows.setArrow(i, new THREE.Vector3(
                        eqPos.x + nx * halfVisual,
                        eqPos.y + ny * halfVisual,
                        eqPos.z + nz * halfVisual
                    ), quat, vlength * this.crystal.arrowScale);
                } else {
                    this.initialGhostArrows.hide(i);
                }

                // FINAL GHOST ARROW
                // Get atom j that atom i maps to
                let j = (this.currentMapping && this.currentMapping[i] !== undefined) ? this.currentMapping[i] : undefined;
                
                // Use ADAPTED vibration components so degenerate bands show cleanly
                let vibrations_j = j !== undefined ? shownComponents[j] : null;
                let vx_j = 0, vy_j = 0, vz_j = 0;
                if (vibrations_j) {
                    vx_j = ghostRe * vibrations_j[0][0] - ghostIm * vibrations_j[0][1];
                    vy_j = ghostRe * vibrations_j[1][0] - ghostIm * vibrations_j[1][1];
                    vz_j = ghostRe * vibrations_j[2][0] - ghostIm * vibrations_j[2][1];
                }
                let v_j = new THREE.Vector3(vx_j, vy_j, vz_j);
                let vlength_j = v_j.length();
                let halfVisual_j = vlength_j * this.crystal.arrowScale * 0.5;

                if (vlength_j > 1e-10) {
                    let nx_j = vx_j / vlength_j;
                    let ny_j = vy_j / vlength_j;
                    let nz_j = vz_j / vlength_j;
                    let quat_j = new THREE.Quaternion().setFromUnitVectors(vec_y, v_j.normalize());
                    this.finalGhostArrows.setArrow(i, new THREE.Vector3(
                        finalPos.x + nx_j * halfVisual_j,
                        finalPos.y + ny_j * halfVisual_j,
                        finalPos.z + nz_j * halfVisual_j
                    ), quat_j, vlength_j * this.crystal.arrowScale);
                } else {
                    this.finalGhostArrows.hide(i);
                }
            }
        }

        // Ghost atom meshes: one per atom type and per state (initial / final).
        if (showGhostAtoms) ghostAtomMatrices.forEach((group, atomNumber) => {
            let material = new THREE.MeshLambertMaterial({
                color: this.crystal.getAtomColorHex(atomNumber),
                transparent: true,
                opacity: 0.15,
                depthWrite: false
            });
            let initialMesh = createStaticInstancedMesh(sphereGeom, material, group.initial, 'symmetry-ghost-initial');
            let finalMesh = createStaticInstancedMesh(sphereGeom, material, group.final, 'symmetry-ghost-final');
            finalMesh.userData.final = true;
            this.crystal.scene.add(initialMesh);
            this.crystal.scene.add(finalMesh);
            this.ghostMeshes.push(initialMesh);
            this.ghostMeshes.push(finalMesh);
        });

        if (withArrows) {
            for (let set of [this.initialGhostArrows, this.finalGhostArrows]) {
                set.commit();
                this.crystal.scene.add(set.mesh);
                this.ghostMeshes.push(set.mesh);
            }
            this.mainArrows.commit();
            this.crystal.scene.add(this.mainArrows.mesh);
        }

        if (!showGhostAtoms) {
            sphereGeom.dispose();
            return;
        }

        // 2. Ghost Bonds at initial and final positions (one instanced mesh
        //    each, so the final ones can be hidden on their own)
        if (this.crystal.bonds && this.crystal.bonds.length > 0) {
            let bondMat = new THREE.MeshLambertMaterial({
                color: 0x666666,
                transparent: true,
                opacity: 0.15,
                depthWrite: false
            });
            let bondGeom = new THREE.CylinderGeometry(0.06, 0.06, 1, 6);
            let yAxis = new THREE.Vector3(0, 1, 0);
            let bondMatrices = [];
            let finalBondMatrices = [];

            // Map each atom position object to its index (bonds reference atom.position)
            let atomIndexByPosition = new Map();
            this.crystal.atomobjects.forEach((atom, index) => atomIndexByPosition.set(atom.position, index));

            let addBondMatrix = (start, end, list = bondMatrices) => {
                let mid = new THREE.Vector3().addVectors(start, end).multiplyScalar(0.5);
                let dir = new THREE.Vector3().subVectors(end, start);
                let len = dir.length();
                dir.normalize();
                dummy.position.copy(mid);
                dummy.scale.set(1, len, 1);
                dummy.quaternion.setFromUnitVectors(yAxis, dir);
                dummy.updateMatrix();
                list.push(dummy.matrix.clone());
            };

            for (let i = 0; i < this.crystal.bonds.length; i++) {
                let bond = this.crystal.bonds[i];
                if (!bond.a || !bond.b) continue;

                // Find equilibrium positions for this bond by matching the position object reference
                let aIndex = atomIndexByPosition.has(bond.a) ? atomIndexByPosition.get(bond.a) : -1;
                let bIndex = atomIndexByPosition.has(bond.b) ? atomIndexByPosition.get(bond.b) : -1;
                if (aIndex < 0 || bIndex < 0) continue;

                let eqA = this.crystal.atompos[aIndex];
                let eqB = this.crystal.atompos[bIndex];

                // INITIAL GHOST BOND
                addBondMatrix(eqA, eqB);

                // Transform endpoints for FINAL GHOST BOND
                let trueA = new THREE.Vector3().copy(eqA).add(center);
                let targetAX = R[0][0]*trueA.x + R[0][1]*trueA.y + R[0][2]*trueA.z + t[0];
                let targetAY = R[1][0]*trueA.x + R[1][1]*trueA.y + R[1][2]*trueA.z + t[1];
                let targetAZ = R[2][0]*trueA.x + R[2][1]*trueA.y + R[2][2]*trueA.z + t[2];
                let finalA = new THREE.Vector3(targetAX, targetAY, targetAZ).sub(center);

                let trueB = new THREE.Vector3().copy(eqB).add(center);
                let targetBX = R[0][0]*trueB.x + R[0][1]*trueB.y + R[0][2]*trueB.z + t[0];
                let targetBY = R[1][0]*trueB.x + R[1][1]*trueB.y + R[1][2]*trueB.z + t[1];
                let targetBZ = R[2][0]*trueB.x + R[2][1]*trueB.y + R[2][2]*trueB.z + t[2];
                let finalB = new THREE.Vector3(targetBX, targetBY, targetBZ).sub(center);

                addBondMatrix(finalA, finalB, finalBondMatrices);
            }

            if (bondMatrices.length > 0) {
                let bondMesh = createStaticInstancedMesh(bondGeom, bondMat, bondMatrices, 'symmetry-ghost-bond');
                let finalBondMesh = createStaticInstancedMesh(bondGeom, bondMat, finalBondMatrices, 'symmetry-ghost-bond');
                finalBondMesh.userData.final = true;
                for (let mesh of [bondMesh, finalBondMesh]) {
                    this.crystal.scene.add(mesh);
                    this.ghostMeshes.push(mesh);
                }
            } else {
                bondGeom.dispose();
                bondMat.dispose();
            }
        }

        // Add emphasis to the primitive unit cell
        if (this.crystal.phonon && this.crystal.phonon.lat) {
            let cellObj = createCellLineObject(this.crystal.phonon.lat, this.crystal.geometricCenter, 0x0284c7);
            cellObj.name = 'symmetry-ghost-cell';
            
            // Make the lines slightly thicker and transparent if possible
            cellObj.material.transparent = true;
            cellObj.material.opacity = 0.8;
            
            this.crystal.scene.add(cellObj);
            this.ghostMeshes.push(cellObj);
        }
    }

    removeGhostLattice() {
        // Geometries and materials can be shared between meshes (e.g. the
        // initial and final ghost atoms of one type): dispose each only once.
        let disposed = new Set();
        let disposeOnce = (resource) => {
            if (resource && !disposed.has(resource)) {
                disposed.add(resource);
                resource.dispose();
            }
        };
        let meshes = this.ghostMeshes.slice();
        if (this.mainArrows) meshes.push(this.mainArrows.mesh);
        for (let mesh of meshes) {
            this.crystal.scene.remove(mesh);
            mesh.traverse((child) => {
                disposeOnce(child.geometry);
                disposeOnce(child.material);
            });
        }
        this.ghostMeshes = [];
        this.mainArrows = null;
        this.initialGhostArrows = null;
        this.finalGhostArrows = null;
    }

    // ─────────────────────────────────────────────
    // CLEANUP (called when material changes)
    // ─────────────────────────────────────────────

    onMaterialChanged() {
        if (this.active) {
            this.deactivate();
        }
    }
}

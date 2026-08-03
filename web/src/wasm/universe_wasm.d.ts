/* tslint:disable */
/* eslint-disable */

export class Sim {
    free(): void;
    [Symbol.dispose](): void;
    dt_seconds(): number;
    is_empty(): boolean;
    len(): number;
    /**
     * Masses relative to the central body, for point sizing. Read once.
     */
    mass_fractions(): Float32Array;
    /**
     * `theta` selects the solver: 0 means exact O(n^2) pairwise, anything
     * above 0 uses Barnes-Hut with that opening angle.
     */
    constructor(seed: number, n: number, r_min_au: number, r_max_au: number, theta: number);
    positions_len(): number;
    positions_ptr(): number;
    /**
     * Refill the render buffer with positions in AU relative to the central
     * body. Call once per frame, then read through `positions_ptr`.
     */
    refresh(): void;
    solver_label(): string;
    /**
     * Hex rather than BigInt: it compares directly against the golden file
     * and prints without ceremony.
     */
    state_hash(): string;
    step(count: number): void;
    /**
     * `f64` because tick counts pass 2^32 quickly; exact up to 2^53.
     */
    tick(): number;
    /**
     * O(n²) in the number of bodies. The caller is expected to throttle it;
     * calling this every frame costs as much as the physics does.
     */
    total_energy(): number;
}

export function golden_bodies(): number;

export function golden_steps(): number;

/**
 * Run the canonical reference universe in the browser and return the same
 * text the native build writes to the golden file.
 *
 * This is the whole cross-platform determinism claim, executable. If the
 * string differs from `crates/kernel/tests/golden/disc_seed42.txt`, then
 * native and wasm are not running the same universe.
 */
export function golden_trajectory(): string;

export type InitInput = RequestInfo | URL | Response | BufferSource | WebAssembly.Module;

export interface InitOutput {
    readonly memory: WebAssembly.Memory;
    readonly __wbg_sim_free: (a: number, b: number) => void;
    readonly golden_bodies: () => number;
    readonly golden_steps: () => number;
    readonly golden_trajectory: () => [number, number];
    readonly sim_dt_seconds: (a: number) => number;
    readonly sim_is_empty: (a: number) => number;
    readonly sim_len: (a: number) => number;
    readonly sim_mass_fractions: (a: number) => [number, number];
    readonly sim_new: (a: number, b: number, c: number, d: number, e: number) => number;
    readonly sim_positions_len: (a: number) => number;
    readonly sim_positions_ptr: (a: number) => number;
    readonly sim_refresh: (a: number) => void;
    readonly sim_solver_label: (a: number) => [number, number];
    readonly sim_state_hash: (a: number) => [number, number];
    readonly sim_step: (a: number, b: number) => void;
    readonly sim_tick: (a: number) => number;
    readonly sim_total_energy: (a: number) => number;
    readonly __wbindgen_externrefs: WebAssembly.Table;
    readonly __wbindgen_free: (a: number, b: number, c: number) => void;
    readonly __wbindgen_start: () => void;
}

export type SyncInitInput = BufferSource | WebAssembly.Module;

/**
 * Instantiates the given `module`, which can either be bytes or
 * a precompiled `WebAssembly.Module`.
 *
 * @param {{ module: SyncInitInput }} module - Passing `SyncInitInput` directly is deprecated.
 *
 * @returns {InitOutput}
 */
export function initSync(module: { module: SyncInitInput } | SyncInitInput): InitOutput;

/**
 * If `module_or_path` is {RequestInfo} or {URL}, makes a request and
 * for everything else, calls `WebAssembly.instantiate` directly.
 *
 * @param {{ module_or_path: InitInput | Promise<InitInput> }} module_or_path - Passing `InitInput` directly is deprecated.
 *
 * @returns {Promise<InitOutput>}
 */
export default function __wbg_init (module_or_path?: { module_or_path: InitInput | Promise<InitInput> } | InitInput | Promise<InitInput>): Promise<InitOutput>;

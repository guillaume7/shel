import './styles/main.scss';
import { WebSocketClient } from './websocket';
import { EtaPlot } from './plots/EtaPlot';
import { VelocityPlot } from './plots/VelocityPlot';
import { QuiverPlot } from './plots/QuiverPlot';
import { DiagPlot } from './plots/DiagPlot';

interface ScenarioInfo {
    display: string;
    description: string;
}

interface ConfigState {
    grid_nx: number;
    grid_ny: number;
    dx: number;
    dy: number;
    dt: number;
    viscosity: number;
    coriolis_f: number;
    ic_scenario: string;
}

type SolverState = 'idle' | 'running' | 'paused' | 'stopped';

const MAX_TRACE_ENTRIES = 200;

class ShelApp {
    private wsClient: WebSocketClient;
    private etaPlot: EtaPlot;
    private velocityPlot: VelocityPlot;
    private quiverPlot: QuiverPlot;
    private diagPlot: DiagPlot;
    private scenarios: Record<string, ScenarioInfo> = {};
    private solverState: SolverState = 'idle';
    private totalSteps = 0;
    private traceEntries: string[] = [];
    private config: ConfigState = {
        grid_nx: 100,
        grid_ny: 100,
        dx: 1000,
        dy: 1000,
        dt: 0.5,
        viscosity: 0,
        coriolis_f: 0,
        ic_scenario: '',
    };

    constructor() {
        const wsUrl = `ws://${window.location.hostname}:${window.location.port}/ws`;
        this.wsClient = new WebSocketClient(wsUrl);

        this.etaPlot = new EtaPlot('plot-eta');
        this.velocityPlot = new VelocityPlot('plot-velocity');
        this.quiverPlot = new QuiverPlot('plot-quiver');
        this.diagPlot = new DiagPlot('plot-diagnostics');

        this.setupWebSocketHandlers();
        this.setupControlHandlers();
        this.setupParameterHandlers();

        this.wsClient.connect();
        this.loadScenarios().then(() => this.loadConfig());
    }

    // ── WebSocket handlers ────────────────────────────────────────────────────

    private setupWebSocketHandlers(): void {
        this.wsClient.on('open', () => this.applySolverState('idle'));
        this.wsClient.on('close', () => {
            const statusEl = document.getElementById('connection-status');
            if (statusEl) {
                statusEl.textContent = 'Disconnected';
                statusEl.className = 'status-chip status-offline';
            }
        });

        this.wsClient.on('state.eta', (message) => {
            const { t, data, shape } = message;
            if (data && shape) {
                this.etaPlot.update(this.decodeBase64ToArray(data, shape), t);
            }
        });

        this.wsClient.on('state.velocity', (message) => {
            const { t, U, V } = message;
            if (U && V && U.data && V.data && U.shape) {
                const uArr = this.decodeBase64ToArray(U.data, U.shape);
                const vArr = this.decodeBase64ToArray(V.data, U.shape);
                this.velocityPlot.update(uArr, vArr, t);
                this.quiverPlot.update(uArr, vArr, t);
            }
        });

        this.wsClient.on('diag.global', (message) => {
            const { t, total_energy, kinetic_energy, potential_energy, volume, enstrophy } = message;
            this.updateDiagnosticValues({ te: total_energy, ke: kinetic_energy, pe: potential_energy, volume, enstrophy });
            this.diagPlot.addPoint(t, { te: total_energy, ke: kinetic_energy, pe: potential_energy, volume, enstrophy });
        });

        this.wsClient.on('event.progress', (message) => {
            const { step, t, message: msg, percent } = message;
            this.updateProgress(step, t, msg, percent);
        });

        // Solver state change events
        this.wsClient.on('event.solver_state', (message) => {
            this.applySolverState(message.state as SolverState);
        });

        // Step-by-step trace events
        this.wsClient.on('event.trace', (message) => {
            const { step, t, eta_max, ke, pe } = message;
            this.addTraceEntry(step, t, eta_max, ke, pe);
            this.updateStepCount(step, this.totalSteps);
            const tEl = document.getElementById('sim-time');
            if (tEl) tEl.textContent = `t = ${(t as number).toFixed(2)} s`;
        });
    }

    // ── Control button handlers ───────────────────────────────────────────────

    private setupControlHandlers(): void {
        const btnStart = document.getElementById('btn-start') as HTMLButtonElement;
        const btnPauseResume = document.getElementById('btn-pause-resume') as HTMLButtonElement;
        const btnReset = document.getElementById('btn-reset') as HTMLButtonElement;
        const btnStep = document.getElementById('btn-step') as HTMLButtonElement;
        const btnClearTrace = document.getElementById('btn-clear-trace') as HTMLButtonElement;

        btnStart?.addEventListener('click', async () => {
            const scenarioSelect = document.getElementById('param-scenario') as HTMLSelectElement;
            if (!scenarioSelect || !scenarioSelect.value) {
                alert('Please select a scenario before starting the simulation.');
                return;
            }
            await this.startSimulation();
        });

        btnPauseResume?.addEventListener('click', async () => {
            if (this.solverState === 'running') {
                await this.pauseSimulation();
            } else if (this.solverState === 'paused') {
                await this.startSimulation();  // resume
            }
        });

        btnReset?.addEventListener('click', async () => {
            await this.resetSimulation();
            this.etaPlot.clear();
            this.velocityPlot.clear();
            this.diagPlot.clear();
            this.quiverPlot.clear();
            this.clearTraceLog();
            this.totalSteps = 0;
            this.updateDiagnosticValues({ te: 0, ke: 0, pe: 0, volume: 0, enstrophy: 0 });
            this.updateProgress(0, 0, 'Ready', 0);
            this.updateStepCount(0, 0);
        });

        btnStep?.addEventListener('click', async () => {
            const scenarioSelect = document.getElementById('param-scenario') as HTMLSelectElement;
            if (!scenarioSelect || !scenarioSelect.value) {
                alert('Please select a scenario before stepping.');
                return;
            }
            const input = document.getElementById('step-count-input') as HTMLInputElement;
            const n = Math.max(1, parseInt(input?.value || '1', 10));
            await this.stepSimulation(n);
        });

        btnClearTrace?.addEventListener('click', () => this.clearTraceLog());
    }

    // ── Parameter handlers ────────────────────────────────────────────────────

    private setupParameterHandlers(): void {
        const inputs = {
            grid_nx: document.getElementById('param-nx') as HTMLInputElement,
            grid_ny: document.getElementById('param-ny') as HTMLInputElement,
            dx: document.getElementById('param-dx') as HTMLInputElement,
            dy: document.getElementById('param-dy') as HTMLInputElement,
            dt: document.getElementById('param-dt') as HTMLInputElement,
            viscosity: document.getElementById('param-nu') as HTMLInputElement,
            coriolis_f: document.getElementById('param-coriolis') as HTMLInputElement,
        };

        const updateNumParam = async (name: keyof ConfigState, value: number) => {
            (this.config as any)[name] = value;
            await this.saveConfig();
        };

        inputs.grid_nx?.addEventListener('change', (e) => updateNumParam('grid_nx', parseInt((e.target as HTMLInputElement).value)));
        inputs.grid_ny?.addEventListener('change', (e) => updateNumParam('grid_ny', parseInt((e.target as HTMLInputElement).value)));
        inputs.dx?.addEventListener('change', (e) => updateNumParam('dx', parseFloat((e.target as HTMLInputElement).value)));
        inputs.dy?.addEventListener('change', (e) => updateNumParam('dy', parseFloat((e.target as HTMLInputElement).value)));
        inputs.dt?.addEventListener('change', (e) => updateNumParam('dt', parseFloat((e.target as HTMLInputElement).value)));
        inputs.viscosity?.addEventListener('change', (e) => updateNumParam('viscosity', parseFloat((e.target as HTMLInputElement).value)));
        inputs.coriolis_f?.addEventListener('change', (e) => updateNumParam('coriolis_f', parseFloat((e.target as HTMLInputElement).value)));

        const scenarioSelect = document.getElementById('param-scenario') as HTMLSelectElement;
        scenarioSelect?.addEventListener('change', async (e) => {
            const scenario = (e.target as HTMLSelectElement).value;
            this.config.ic_scenario = scenario;
            this.updateScenarioDescription(scenario);

            if (scenario === 'tc_geostrophic' || scenario === 'tc_taylor') {
                this.config.coriolis_f = 1.0e-4;
                if (inputs.coriolis_f) inputs.coriolis_f.value = '0.0001';
            } else if (scenario !== '') {
                this.config.coriolis_f = 0.0;
                if (inputs.coriolis_f) inputs.coriolis_f.value = '0';
            }
            await this.saveConfig();
        });
    }

    // ── Solver state management ───────────────────────────────────────────────

    private applySolverState(state: SolverState): void {
        this.solverState = state;

        const btnStart = document.getElementById('btn-start') as HTMLButtonElement;
        const btnPause = document.getElementById('btn-pause-resume') as HTMLButtonElement;
        const btnStep = document.getElementById('btn-step') as HTMLButtonElement;
        const chip = document.getElementById('solver-state-chip');
        const statusEl = document.getElementById('connection-status');

        if (statusEl) {
            // If we receive any solver state event, connection is live
            statusEl.textContent = 'Connected';
            statusEl.className = 'status-chip status-online';
        }

        const labels: Record<SolverState, string> = {
            idle: 'IDLE', running: 'RUNNING', paused: 'PAUSED', stopped: 'STOPPED'
        };
        if (chip) {
            chip.textContent = labels[state] ?? state.toUpperCase();
            chip.className = `state-chip state-${state}`;
        }

        switch (state) {
            case 'idle':
                if (btnStart) { btnStart.disabled = false; btnStart.textContent = '▶ Start'; }
                if (btnPause) { btnPause.disabled = true; btnPause.textContent = '⏸ Pause'; }
                if (btnStep) btnStep.disabled = false;
                break;
            case 'running':
                if (btnStart) { btnStart.disabled = true; }
                if (btnPause) { btnPause.disabled = false; btnPause.textContent = '⏸ Pause'; }
                if (btnStep) btnStep.disabled = true;
                break;
            case 'paused':
                if (btnStart) { btnStart.disabled = false; btnStart.textContent = '▶ Resume'; }
                if (btnPause) { btnPause.disabled = false; btnPause.textContent = '▶ Resume'; }
                if (btnStep) btnStep.disabled = false;
                break;
            case 'stopped':
                if (btnStart) { btnStart.disabled = false; btnStart.textContent = '▶ Start'; }
                if (btnPause) { btnPause.disabled = true; btnPause.textContent = '⏸ Pause'; }
                if (btnStep) btnStep.disabled = false;
                break;
        }
    }

    // ── API calls ─────────────────────────────────────────────────────────────

    private async startSimulation(): Promise<void> {
        try {
            await fetch('/api/control/start', { method: 'POST' });
        } catch (e) { console.error('start failed', e); }
    }

    private async pauseSimulation(): Promise<void> {
        try {
            await fetch('/api/control/pause', { method: 'POST' });
        } catch (e) { console.error('pause failed', e); }
    }

    private async resetSimulation(): Promise<void> {
        try {
            await fetch('/api/control/reset', { method: 'POST' });
        } catch (e) { console.error('reset failed', e); }
    }

    private async stepSimulation(n: number): Promise<void> {
        const btnStep = document.getElementById('btn-step') as HTMLButtonElement;
        if (btnStep) btnStep.disabled = true;
        try {
            const resp = await fetch(`/api/control/step?n=${n}`, { method: 'POST' });
            if (resp.ok) {
                const result = await resp.json();
                this.totalSteps = result.total_steps ?? this.totalSteps;
                this.updateStepCount(result.step ?? 0, this.totalSteps);
            }
        } catch (e) { console.error('step failed', e); }
        finally {
            if (this.solverState !== 'running') {
                if (btnStep) btnStep.disabled = false;
            }
        }
    }

    // ── Scenario / config helpers ─────────────────────────────────────────────

    private updateScenarioDescription(scenario: string): void {
        const descEl = document.getElementById('scenario-description');
        if (!descEl) return;
        descEl.textContent = (scenario && this.scenarios[scenario])
            ? this.scenarios[scenario].description
            : '';
    }

    private async loadScenarios(): Promise<void> {
        try {
            const response = await fetch('/api/scenarios');
            this.scenarios = await response.json();
        } catch (e) { console.error('Failed to load scenarios:', e); }
    }

    private async loadConfig(): Promise<void> {
        try {
            const result = await (await fetch('/api/config')).json();
            if (result.grid) {
                this.config.grid_nx = result.grid.nx ?? this.config.grid_nx;
                this.config.grid_ny = result.grid.ny ?? this.config.grid_ny;
                this.config.dx = result.grid.dx ?? this.config.dx;
                this.config.dy = result.grid.dy ?? this.config.dy;
            }
            if (result.model) {
                this.config.dt = result.model.timestep ?? this.config.dt;
                this.config.viscosity = result.model.viscosity ?? this.config.viscosity;
                this.config.coriolis_f = result.model.coriolis_parameter ?? this.config.coriolis_f;
                this.totalSteps = result.model.num_steps ?? this.totalSteps;
            }
            // Populate inputs
            const setVal = (id: string, v: string | number) => {
                const el = document.getElementById(id) as HTMLInputElement | null;
                if (el) el.value = String(v);
            };
            setVal('param-nx', this.config.grid_nx);
            setVal('param-ny', this.config.grid_ny);
            setVal('param-dx', this.config.dx);
            setVal('param-dy', this.config.dy);
            setVal('param-dt', this.config.dt);
            setVal('param-nu', this.config.viscosity);
            setVal('param-coriolis', this.config.coriolis_f);
        } catch (e) { console.error('Failed to load config:', e); }
    }

    private async saveConfig(): Promise<void> {
        try {
            const body: Record<string, any> = {
                grid_nx: this.config.grid_nx,
                grid_ny: this.config.grid_ny,
                dx: this.config.dx,
                dy: this.config.dy,
                dt: this.config.dt,
                viscosity: this.config.viscosity,
                coriolis_f: this.config.coriolis_f,
            };
            if (this.config.ic_scenario) body['ic_scenario'] = this.config.ic_scenario;
            await fetch('/api/config', {
                method: 'POST',
                headers: { 'Content-Type': 'application/json' },
                body: JSON.stringify(body),
            });
        } catch (e) { console.error('Failed to save config:', e); }
    }

    // ── UI helpers ────────────────────────────────────────────────────────────

    private decodeBase64ToArray(base64: string, shape: number[]): number[][] {
        const binaryString = atob(base64);
        const bytes = new Uint8Array(binaryString.length);
        for (let i = 0; i < binaryString.length; i++) bytes[i] = binaryString.charCodeAt(i);
        const float64Array = new Float64Array(bytes.buffer);
        const [ny, nx] = shape;
        const array2d: number[][] = [];
        for (let i = 0; i < ny; i++) {
            array2d.push(Array.from(float64Array.slice(i * nx, (i + 1) * nx)));
        }
        return array2d;
    }

    private updateDiagnosticValues(diag: { te?: number; ke?: number; pe?: number; volume?: number; enstrophy?: number }): void {
        const fmt = (v: number | undefined) => v !== undefined ? v.toExponential(3) : '–';
        const set = (id: string, v: number | undefined) => {
            const el = document.getElementById(id);
            if (el) el.textContent = fmt(v);
        };
        set('diag-energy', diag.te);
        set('diag-ke', diag.ke);
        set('diag-pe', diag.pe);
        set('diag-volume', diag.volume);
        set('diag-enstrophy', diag.enstrophy);
    }

    private updateProgress(step: number, t: number, message: string, percent: number): void {
        const timeEl = document.getElementById('sim-time');
        const progressBar = document.getElementById('progress-bar');
        const progressMsg = document.getElementById('progress-message');

        this.updateStepCount(step, this.totalSteps);
        if (timeEl) timeEl.textContent = `t = ${t.toFixed(2)} s`;
        if (progressBar) progressBar.style.width = `${percent}%`;
        if (progressMsg) progressMsg.textContent = message;
    }

    private updateStepCount(step: number, total: number): void {
        const el = document.getElementById('step-count');
        if (el) el.textContent = total > 0 ? `Step: ${step} / ${total}` : `Step: ${step}`;
    }

    // ── Trace log ─────────────────────────────────────────────────────────────

    private addTraceEntry(step: number, t: number, eta_max: number, ke: number, pe: number): void {
        const fmt = (v: number) => v.toExponential(3);
        const entry = `<span class="trace-step">#${step}</span>` +
            `<span class="trace-t">t=${t.toFixed(1)}s</span>` +
            `<span class="trace-val" title="max|η|">η=${fmt(eta_max)}</span>` +
            `<span class="trace-val" title="Kinetic Energy">KE=${fmt(ke)}</span>` +
            `<span class="trace-val" title="Potential Energy">PE=${fmt(pe)}</span>`;

        this.traceEntries.unshift(entry);  // newest first
        if (this.traceEntries.length > MAX_TRACE_ENTRIES) {
            this.traceEntries.length = MAX_TRACE_ENTRIES;
        }
        this.renderTraceLog();
    }

    private renderTraceLog(): void {
        const log = document.getElementById('trace-log');
        if (!log) return;
        if (this.traceEntries.length === 0) {
            log.innerHTML = '<div class="trace-empty">No trace events yet.<br>Use Step or run the simulation.</div>';
            return;
        }
        log.innerHTML = this.traceEntries
            .map((e) => `<div class="trace-entry">${e}</div>`)
            .join('');
    }

    private clearTraceLog(): void {
        this.traceEntries = [];
        this.renderTraceLog();
    }
}

document.addEventListener('DOMContentLoaded', () => {
    new ShelApp();
});

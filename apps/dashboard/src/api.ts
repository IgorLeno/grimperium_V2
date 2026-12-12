export interface Health {
  status: string
  can_dispatch: boolean
}

export interface DatasetProgress {
  queue: TrainingProgress
  semi_imperium: {
    path: string
    exists: boolean
    molecules: number
    runs: number
    calculations: number
    states: Record<string, number>
  }
}

export interface ExperimentalSummary {
  path: string
  rows: number
  by_source: Record<string, number>
  by_source_family: Record<string, number>
  flags: Record<string, number>
  uncertainty_kind: Record<string, number>
}

export interface ComparisonPoint {
  exp_id: string
  mol_id: string
  smiles: string
  nheavy: number
  source: string
  H298_exp: number
  uncertainty: number | null
  H298_cbs: number
  cbs_minus_exp: number
  conflict_flag: boolean
  low_priority_only: boolean
  validation_only: boolean
}

export interface ExperimentalComparison {
  path: string
  units: string
  stats: {
    n: number
    mae: number | null
    bias: number | null
    rmse: number | null
  }
  points: ComparisonPoint[]
}

async function requestJson<T>(path: string, init: RequestInit): Promise<T> {
  let response: Response
  try {
    response = await fetch(path, init)
  } catch (error) {
    if (init.signal?.aborted) throw error
    throw new Error(`Não foi possível conectar à API (${path}). Verifique se o servidor está ativo.`, { cause: error })
  }

  if (!response.ok) {
    const body: unknown = await response.json().catch(() => null)
    const detail =
      typeof body === 'object' && body !== null && 'detail' in body
        ? String(body.detail)
        : response.statusText || 'erro desconhecido'
    const file =
      typeof body === 'object' && body !== null && 'path' in body
        ? ` (${String(body.path)})`
        : ''
    const hint = response.status === 500 || response.status === 502
      ? ' Verifique se a API está ativa na porta 8000.'
      : ''
    throw new Error(`${path}: ${response.status} — ${detail}${file}${hint}`)
  }
  return (await response.json()) as T
}

export function getJson<T>(path: string, signal: AbortSignal): Promise<T> {
  return requestJson<T>(path, { signal })
}

export function postJson<T>(path: string, body: unknown = {}): Promise<T> {
  return requestJson<T>(path, {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify(body),
  })
}

export type TableKey = 'exp' | 'cbs'

export interface HistogramBin {
  start: number
  end: number
  count: number
}

export interface Histogram {
  column: string
  label: string
  unit: string
  n: number
  below: number
  above: number
  mean: number | null
  median: number | null
  p05: number | null
  p95: number | null
  minimum: number | null
  maximum: number | null
  bins: HistogramBin[]
}

export interface SizeStats {
  nheavy: number
  n: number
  mean: number
  mean_abs: number
}

export interface ProfilePair {
  id: string
  x: number
  y: number
  nheavy: number | null
}

export interface DatasetProfile {
  key: TableKey
  title: string
  path: string
  rows: number
  unique_smiles: number | null
  nheavy: Record<string, number>
  composition: Record<'CH' | 'CHO' | 'CHN' | 'CHNO', number>
  categories: Record<string, Record<string, number>>
  histograms: Histogram[]
  by_nheavy: SizeStats[]
  pairs: ProfilePair[]
  pairs_total: number
  missing_columns: string[]
  manifest: Record<string, unknown> | null
}

export type Cell = string | number | boolean | null

export interface TablePage {
  key: TableKey
  columns: string[]
  total: number
  matched: number
  offset: number
  limit: number
  rows: Record<string, Cell>[]
}

/** Moléculas da fila de treinamento por etapa; `total` é o denominador. */
export interface TrainingProgress {
  total: number
  ok: number
  pending: number
  rerun: number
  running: number
  skipped: number
  /** Na reserva de uma célula: fora da fila, ainda sem calcular. */
  reserved: number
}

export interface TrainingJob {
  state: 'idle' | 'running' | 'stopping' | 'finished' | 'failed' | 'stale'
  pid: number | null
  started_at: string | null
  heartbeat_at: string | null
  finished_at: string | null
  workers: number
  limit: number | null
  done: number
  failed: number
  message: string
  stop_requested: boolean
}

export interface TrainingFailure { mol_id: string; reason: string; at: string }

/** Molécula marcada como em cálculo; `started_at` é quando foi despachada. */
export interface TrainingInFlight {
  mol_id: string
  smiles: string
  nheavy: number
  started_at: string | null
  /** Computador que reservou a molécula (`central` ou o id da célula). */
  cell_id?: string | null
}

export interface TrainingCompleted {
  mol_id: string
  smiles: string
  h298_pm7: number
  delta_kcal_mol: number | null
  elapsed_s: number | null
  conformers_evaluated: number | null
  finished_at: string
}

export interface TrainingActivity {
  in_flight: TrainingInFlight[]
  recent: TrainingCompleted[]
  /** Tempo médio por molécula aceita desde o início da rodada. */
  mean_elapsed_s: number | null
}

export interface TrainingStatus {
  progress: TrainingProgress
  job: TrainingJob
  geometries: number
  failures: TrainingFailure[]
  activity: TrainingActivity
  cpu_count: number
}

/** Uma célula (computador remoto) como a central a vê; nunca o token. */
export interface CellSummary {
  cell_id: string
  name: string
  /** online · late · silent · never_seen · version_mismatch · blocked · revoked */
  state: string
  admission: string
  /** Progresso do teste de admissão (pending) ou motivo do bloqueio (blocked). */
  admission_note: string | null
  host: string | null
  cores: number | null
  workers: number | null
  crest_threads: number | null
  program_versions: Record<string, string>
  refusal: string | null
  created_at: string
  registered_at: string | null
  last_seen_at: string | null
  revoked_at: string | null
  held: number
  /** Parte de `held` que espera na reserva, sem calcular. */
  reserved: number
}

export interface CellCreated { cell: CellSummary; token: string }

/**
 * Pede o pacote da célula (zip com token novo) e dispara o download.
 * O zip só existe na memória do navegador até ser salvo.
 */
export async function downloadCellPackage(cellId: string, centralUrl: string): Promise<string> {
  const path = `/api/cells/${encodeURIComponent(cellId)}/package`
  let response: Response
  try {
    response = await fetch(path, {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({ central_url: centralUrl }),
    })
  } catch (error) {
    throw new Error(`Não foi possível conectar à API (${path}). Verifique se o servidor está ativo.`, { cause: error })
  }
  if (!response.ok) {
    const body: unknown = await response.json().catch(() => null)
    const detail = typeof body === 'object' && body !== null && 'detail' in body
      ? (typeof body.detail === 'string' ? body.detail : 'endereço da central inválido (use http://IP:porta)')
      : response.statusText || 'erro desconhecido'
    throw new Error(`${response.status} — ${detail}`)
  }
  const match = /filename="([^"]+)"/.exec(response.headers.get('Content-Disposition') ?? '')
  const filename = match?.[1] ?? 'celula.zip'
  const url = URL.createObjectURL(await response.blob())
  const link = document.createElement('a')
  link.href = url
  link.download = filename
  document.body.append(link)
  link.click()
  link.remove()
  // Revogar na hora pode cancelar o download em alguns navegadores.
  window.setTimeout(() => URL.revokeObjectURL(url), 60_000)
  return filename
}

export type ModelName = 'krr' | 'xgb' | 'ensemble'

export interface ModelMetrics {
  rmse: number
  mae: number
  r2: number
  max_error: number
  mape: number | null
}

export interface ModelGate {
  passed: boolean
  checks: { metric: string; limit: number; ok: boolean }[]
}

export interface ModelResult {
  model: ModelName
  w_krr: number
  w_xgb: number
  train: ModelMetrics
  test: ModelMetrics
  gate: ModelGate
  artifact: string
}

export interface ModelRun {
  id: string
  state: 'queued' | 'running' | 'finished' | 'failed' | 'cancelled' | 'stale'
  phase: string
  message: string
  created_at: string
  finished_at: string | null
  request: { models: ModelName[]; w_krr: number }
  dataset: {
    n_total: number
    n_train: number
    n_test: number
    signature: string
    other_signatures: number
    feature_schema_id: string
    n_features: number
    nheavy_min: number
    nheavy_max: number
    descriptors_failed_now: number
  } | null
  baseline_pm7: ModelMetrics | null
  results: ModelResult[]
}

export interface ModelReadiness {
  finished: number
  usable: number
  descriptors_ready: number
  descriptors_failed: number
  other_signatures: number
  signature: string | null
  train: number
  test: number
  nheavy_min: number | null
  nheavy_max: number | null
  min_molecules: number
  domain_nheavy_max: number
  can_train: boolean
}

export interface ModelOverview {
  readiness: ModelReadiness
  runs: ModelRun[]
}

export interface ModelTestPoint {
  mol_id: string
  smiles: string
  nheavy: number
  cbs: number
  pm7: number
  predicted: number
}

export interface ModelRunDetails {
  run: ModelRun
  details: Partial<Record<ModelName, {
    points: ModelTestPoint[]
    by_nheavy: { nheavy: number; n: number; mean: number; mean_abs: number }[]
  }>>
}

export interface ResolvedMolecule { smiles: string; name: string | null; charge: number; multiplicity: number; cid: number | null }

export interface ResolveResponse {
  status: 'resolved' | 'ambiguous' | 'unresolved' | 'invalid'
  message: string | null
  molecule: ResolvedMolecule | null
  candidates: ResolvedMolecule[]
}

export interface PredictionResult {
  /** De onde veio o PM7: fila de treino, calculado agora ou previsão anterior. */
  source: 'fila' | 'calculado' | 'previsao'
  /** Previsão cujo protocolo 2 foi reaproveitado. */
  reused_from?: string | null
  h298_pm7: number
  delta: number
  h298_predicted: number
  nheavy: number
  mol_id: string | null
  h298_cbs: number | null
  in_training: boolean
  out_of_range: boolean
  descriptors_missing: boolean
  h298_exp: number | null
  exp_source: string | null
  exp_conflict: boolean
}

export interface Prediction {
  id: string
  state: ModelRun['state']
  phase: string
  message: string
  created_at: string
  finished_at: string | null
  request: { smiles: string; name: string | null; charge: number; multiplicity: number; model_run_id: string; model: ModelName; recalculate?: boolean; batch?: string | null }
  result: PredictionResult | null
}

export interface DiagnosedMolecule extends ResolvedMolecule {
  /** Id na fila de treinamento, se a molécula está lá. */
  mol_id: string | null
  /** PM7 já calculado no protocolo atual; `null`: precisa rodar. */
  h298_pm7: number | null
  /** Fila de treino ou previsão anterior; `null` sem PM7. */
  pm7_origin?: 'fila' | 'previsao' | null
}

export interface DiagnosedLine {
  line: number
  text: string
  status: ResolveResponse['status']
  message: string | null
  molecule: DiagnosedMolecule | null
  candidates: DiagnosedMolecule[]
}

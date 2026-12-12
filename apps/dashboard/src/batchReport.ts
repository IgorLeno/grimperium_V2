import type { Prediction } from './api'

const two = new Intl.NumberFormat('pt-BR', { minimumFractionDigits: 2, maximumFractionDigits: 2 })

export interface ReportRow {
  name: string; smiles: string; state: Prediction['state']; nheavy: number | null; pm7: number | null; source: string
  delta: number | null; predicted: number | null; cbs: number | null; exp: number | null; expSource: string
}

const sourceLabel: Record<NonNullable<Prediction['result']>['source'], string> = { fila: 'fila', calculado: 'calculado', previsao: 'previsão anterior' }

export function reportRows(items: Prediction[]): ReportRow[] {
  return items.map((p) => {
    const r = p.result
    return {
      name: p.request.name ?? '', smiles: p.request.smiles, state: p.state, nheavy: r?.nheavy ?? null,
      pm7: r?.h298_pm7 ?? null, source: r ? sourceLabel[r.source] : '',
      delta: r?.delta ?? null, predicted: r?.h298_predicted ?? null, cbs: r?.h298_cbs ?? null,
      exp: typeof r?.h298_exp === 'number' ? r.h298_exp : null, expSource: r?.exp_source ?? '',
    }
  })
}

export const diff = (a: number | null, b: number | null) => (a === null || b === null ? null : a - b)
export const cell = (value: number | null) => (value === null ? '—' : two.format(value))

/** Abaixo disto (kcal/mol) a variação do |erro| conta como "igual": é o arredondamento da tabela. */
export const SAME_ERROR = 0.005

export type Outcome = 'melhorou' | 'piorou' | 'igual'

/** Uma molécula com PM7, previsto e EXP: os dois desvios e o que a correção fez com o |erro|. */
export interface ExpComparison {
  row: ReportRow
  pm7Error: number
  predictedError: number
  /** |previsto − EXP| − |PM7 − EXP|: negativo = a correção aproximou do experimental. */
  change: number
  outcome: Outcome
}

export interface ErrorStats { mae: number; bias: number; rmse: number; maxAbs: number; sumAbs: number }

export interface ExpSummary {
  n: number
  pm7: ErrorStats
  predicted: ErrorStats
  improved: number
  worsened: number
  same: number
  /** Soma das reduções do |erro| nas que melhoraram (valor positivo). */
  gained: number
  /** Soma dos aumentos do |erro| nas que pioraram (valor positivo). */
  lost: number
}

export function outcomeOf(change: number): Outcome {
  return Math.abs(change) < SAME_ERROR ? 'igual' : change < 0 ? 'melhorou' : 'piorou'
}

export function expComparisons(rows: ReportRow[]): ExpComparison[] {
  return rows.flatMap((row) => {
    if (row.pm7 === null || row.predicted === null || row.exp === null) return []
    const pm7Error = row.pm7 - row.exp
    const predictedError = row.predicted - row.exp
    const change = Math.abs(predictedError) - Math.abs(pm7Error)
    return [{ row, pm7Error, predictedError, change, outcome: outcomeOf(change) }]
  })
}

function errorStats(errors: number[]): ErrorStats {
  const abs = errors.map(Math.abs)
  const sumAbs = abs.reduce((sum, e) => sum + e, 0)
  return {
    mae: sumAbs / errors.length,
    bias: errors.reduce((sum, e) => sum + e, 0) / errors.length,
    rmse: Math.sqrt(errors.reduce((sum, e) => sum + e * e, 0) / errors.length),
    maxAbs: Math.max(...abs),
    sumAbs,
  }
}

/** Estatísticas só das moléculas com PM7, previsto e EXP: as duas séries comparam o mesmo conjunto. */
export function expSummary(comparisons: ExpComparison[]): ExpSummary | null {
  if (comparisons.length === 0) return null
  const count = (outcome: Outcome) => comparisons.filter((c) => c.outcome === outcome).length
  const total = (outcome: Outcome) => comparisons.filter((c) => c.outcome === outcome).reduce((sum, c) => sum + Math.abs(c.change), 0)
  return {
    n: comparisons.length,
    pm7: errorStats(comparisons.map((c) => c.pm7Error)),
    predicted: errorStats(comparisons.map((c) => c.predictedError)),
    improved: count('melhorou'),
    worsened: count('piorou'),
    same: count('igual'),
    gained: total('melhorou'),
    lost: total('piorou'),
  }
}

/** CSV com ponto decimal e vírgula separadora, para máquinas e planilhas. */
export function reportCsv(items: Prediction[]): string {
  const quote = (value: string) => (/[",\n]/.test(value) ? `"${value.replace(/"/g, '""')}"` : value)
  const num = (value: number | null) => (value === null ? '' : value.toFixed(3))
  const header = ['nome', 'smiles', 'estado', 'nheavy', 'h298_pm7', 'origem_pm7', 'delta', 'h298_previsto', 'h298_cbs', 'h298_exp', 'fonte_exp', 'previsto_menos_exp', 'pm7_menos_exp', 'previsto_menos_cbs', 'variacao_erro_abs', 'resultado']
  const rows = reportRows(items)
  const byRow = new Map(expComparisons(rows).map((c) => [c.row, c]))
  const lines = rows.map((r) => [
    quote(r.name), quote(r.smiles), r.state, r.nheavy === null ? '' : String(r.nheavy), num(r.pm7), r.source, num(r.delta),
    num(r.predicted), num(r.cbs), num(r.exp), quote(r.expSource), num(diff(r.predicted, r.exp)), num(diff(r.pm7, r.exp)), num(diff(r.predicted, r.cbs)),
    num(byRow.get(r)?.change ?? null), byRow.get(r)?.outcome ?? '',
  ].join(','))
  return [header.join(','), ...lines].join('\n') + '\n'
}


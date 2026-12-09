import type { Prediction } from './api'

const two = new Intl.NumberFormat('pt-BR', { minimumFractionDigits: 2, maximumFractionDigits: 2 })

export interface ReportRow {
  name: string; smiles: string; state: Prediction['state']; nheavy: number | null; pm7: number | null; source: string
  delta: number | null; predicted: number | null; cbs: number | null; exp: number | null; expSource: string
}

export function reportRows(items: Prediction[]): ReportRow[] {
  return items.map((p) => {
    const r = p.result
    return {
      name: p.request.name ?? '', smiles: p.request.smiles, state: p.state, nheavy: r?.nheavy ?? null,
      pm7: r?.h298_pm7 ?? null, source: r ? (r.source === 'fila' ? 'fila' : 'calculado') : '',
      delta: r?.delta ?? null, predicted: r?.h298_predicted ?? null, cbs: r?.h298_cbs ?? null,
      exp: typeof r?.h298_exp === 'number' ? r.h298_exp : null, expSource: r?.exp_source ?? '',
    }
  })
}

export const diff = (a: number | null, b: number | null) => (a === null || b === null ? null : a - b)
export const cell = (value: number | null) => (value === null ? '—' : two.format(value))

/** Erro absoluto médio contra a referência, só nas linhas que têm as duas. */
export function mae(rows: ReportRow[], value: (r: ReportRow) => number | null, reference: (r: ReportRow) => number | null) {
  const errors = rows.map((r) => diff(value(r), reference(r))).filter((e): e is number => e !== null)
  return errors.length === 0 ? null : { n: errors.length, value: errors.reduce((sum, e) => sum + Math.abs(e), 0) / errors.length }
}

/** CSV com ponto decimal e vírgula separadora, para máquinas e planilhas. */
export function reportCsv(items: Prediction[]): string {
  const quote = (value: string) => (/[",\n]/.test(value) ? `"${value.replace(/"/g, '""')}"` : value)
  const num = (value: number | null) => (value === null ? '' : value.toFixed(3))
  const header = ['nome', 'smiles', 'estado', 'nheavy', 'h298_pm7', 'origem_pm7', 'delta', 'h298_previsto', 'h298_cbs', 'h298_exp', 'fonte_exp', 'previsto_menos_exp', 'pm7_menos_exp', 'previsto_menos_cbs']
  const lines = reportRows(items).map((r) => [
    quote(r.name), quote(r.smiles), r.state, r.nheavy === null ? '' : String(r.nheavy), num(r.pm7), r.source, num(r.delta),
    num(r.predicted), num(r.cbs), num(r.exp), quote(r.expSource), num(diff(r.predicted, r.exp)), num(diff(r.pm7, r.exp)), num(diff(r.predicted, r.cbs)),
  ].join(','))
  return [header.join(','), ...lines].join('\n') + '\n'
}


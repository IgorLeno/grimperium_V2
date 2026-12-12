import { useState } from 'react'
import { postJson } from './api'
import type { DiagnosedLine, DiagnosedMolecule, ModelName, Prediction } from './api'
import { SectionHeading } from './StoryVisuals'
import { formatDuration } from './trainingRun'
import { useNow } from './useNow'
import { cell, diff, expComparisons, expSummary, outcomeOf, reportCsv, reportRows } from './batchReport'
import type { ExpSummary, Outcome } from './batchReport'
import { DeviationChart, LegendRow, ParityChart } from './Charts'
import type { ParityDatum } from './Charts'
import { CHEMICAL_ACCURACY } from './stats'
import { formatSigned, series } from './theme'

const number = new Intl.NumberFormat('pt-BR')
const percent = new Intl.NumberFormat('pt-BR', { maximumFractionDigits: 1 })
const two = new Intl.NumberFormat('pt-BR', { minimumFractionDigits: 2, maximumFractionDigits: 2 })
const MAX_LINES = 200

type Action = 'keep' | 'recalculate'
interface Row { diagnosis: DiagnosedLine; molecule: DiagnosedMolecule | null; action: Action }

/** Lista colada ou arquivo → diagnóstico (PM7 já na fila?) → fila de previsões. */
export function BatchForm({ runId, model, onQueued }: { runId: string; model: ModelName; onQueued: () => void }) {
  const [text, setText] = useState('')
  const [rows, setRows] = useState<Row[] | null>(null)
  const [busy, setBusy] = useState(false)
  const [error, setError] = useState<string | null>(null)
  const lines = text.split('\n').filter((line) => line.trim() !== '')

  const work = async (task: () => Promise<void>) => {
    setBusy(true)
    setError(null)
    try { await task() } catch (failure) {
      setError(String(failure instanceof Error ? failure.message : failure))
    } finally { setBusy(false) }
  }
  const load = (file: File | undefined) => file && void file.text().then((content) => { setText(content); setRows(null) })
  const diagnose = () => void work(async () => {
    const answer = await postJson<DiagnosedLine[]>('/api/predict/diagnose', { lines })
    setRows(answer.map((diagnosis) => ({ diagnosis, molecule: diagnosis.molecule, action: 'keep' })))
  })
  const update = (index: number, change: Partial<Row>) => setRows((current) => current && current.map((row, i) => (i === index ? { ...row, ...change } : row)))
  const chosen = (rows ?? []).filter((row): row is Row & { molecule: DiagnosedMolecule } => row.molecule !== null)
  const toCompute = chosen.filter((row) => row.molecule.h298_pm7 === null || row.action === 'recalculate').length
  const calculate = () => void work(async () => {
    await postJson<Prediction[]>('/api/predict/batch', {
      model_run_id: runId, model,
      items: chosen.map(({ molecule, action }) => ({
        smiles: molecule.smiles, name: molecule.name, charge: molecule.charge, multiplicity: molecule.multiplicity,
        recalculate: molecule.h298_pm7 !== null && action === 'recalculate',
      })),
    })
    setRows(null)
    setText('')
    onQueued()
  })

  return (
    <>
      <label className="batch-input">Uma molécula por linha: o nome (consultado no PubChem), ou <code>nome,SMILES</code>, <code>nome;SMILES</code> ou só o SMILES. Linhas com <code>#</code> e um cabeçalho <code>nome,smiles</code> são ignorados.
        <textarea value={text} rows={8} placeholder={'Ethanol\nMethyl acetate;CC(=O)OC\nCCO'}
          onChange={(e) => { setText(e.target.value); setRows(null) }} />
      </label>
      <div className="training-controls">
        <label>Ou um arquivo (.csv, .tsv, .txt)
          <input type="file" accept=".csv,.tsv,.txt,text/csv,text/plain" onChange={(e) => load(e.target.files?.[0])} />
        </label>
        <button type="button" className="primary-button" disabled={busy || lines.length === 0 || lines.length > MAX_LINES + 1} onClick={diagnose}>
          {busy && rows === null ? 'Diagnosticando…' : `Diagnosticar ${number.format(lines.length)} ${lines.length === 1 ? 'linha' : 'linhas'}`}
        </button>
      </div>
      {lines.length > MAX_LINES + 1 && <p role="alert" className="error-state">No máximo {MAX_LINES} moléculas por lista.</p>}
      {rows && (
        <>
          <p role="status">
            {number.format(chosen.length - toCompute)} com PM7 já calculado (fila ou previsão anterior) · {number.format(toCompute)} a calcular (protocolo 2, aqui na central) · {number.format(rows.length - chosen.length)} de fora
          </p>
          <div className="model-table__scroll">
            <table className="model-table">
              <thead><tr><th>Linha</th><th>Entrada</th><th>Molécula</th><th>PM7 já calculado</th><th>O que fazer</th></tr></thead>
              <tbody>
                {rows.map((row, index) => (
                  <tr key={row.diagnosis.line}>
                    <td>{row.diagnosis.line}</td>
                    <td>{row.diagnosis.text}</td>
                    <td><MoleculeCell row={row} onPick={(molecule) => update(index, { molecule })} /></td>
                    <td>{row.molecule?.h298_pm7 == null ? '—' : `${two.format(row.molecule.h298_pm7)} (${row.molecule.pm7_origin === 'previsao' ? 'previsão anterior' : row.molecule.mol_id})`}</td>
                    <td>{row.molecule === null ? 'Fica de fora'
                      : row.molecule.h298_pm7 === null ? 'Calcular PM7'
                        : (
                          <select aria-label={`PM7 de ${row.molecule.name ?? row.molecule.smiles}`} value={row.action}
                            onChange={(e) => update(index, { action: e.target.value as Action })}>
                            <option value="keep">Manter o já calculado</option>
                            <option value="recalculate">Calcular de novo</option>
                          </select>
                        )}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
          <div className="training-controls">
            <button type="button" className="primary-button" disabled={busy || chosen.length === 0} onClick={calculate}>
              Calcular e prever {number.format(chosen.length)} {chosen.length === 1 ? 'molécula' : 'moléculas'}
            </button>
          </div>
        </>
      )}
      {error && <p role="alert" className="error-state">{error}</p>}
    </>
  )
}

function MoleculeCell({ row, onPick }: { row: Row; onPick: (molecule: DiagnosedMolecule) => void }) {
  const { diagnosis, molecule } = row
  if (diagnosis.candidates.length > 0) {
    return (
      <select aria-label={`Estrutura da linha ${diagnosis.line}`} value={molecule?.smiles ?? ''}
        onChange={(e) => { const found = diagnosis.candidates.find((c) => c.smiles === e.target.value); if (found) onPick(found) }}>
        <option value="" disabled>Ambíguo: escolha a estrutura</option>
        {diagnosis.candidates.map((c) => <option key={c.smiles} value={c.smiles}>{c.smiles}{c.cid ? ` · CID ${c.cid}` : ''}</option>)}
      </select>
    )
  }
  if (!molecule) return <span className="error-state">{diagnosis.message ?? (diagnosis.status === 'invalid' ? 'Entrada inválida' : 'Não encontrada')}</span>
  return <>{molecule.name} <code>{molecule.smiles}</code>{molecule.cid ? ` · CID ${molecule.cid}` : ''}</>
}

/** Previsões de um lote, na ordem em que entraram na fila. */
function batchesOf(predictions: Prediction[]): { id: string; items: Prediction[] }[] {
  const groups = new Map<string, Prediction[]>()
  for (const p of [...predictions].reverse()) {
    const id = p.request.batch
    if (id) groups.set(id, [...(groups.get(id) ?? []), p])
  }
  return [...groups].map(([id, items]) => ({ id, items })).reverse()
}

const isLive = (p: Prediction) => p.state === 'queued' || p.state === 'running'

/** Rodada do lote no visual da aba Calcular PM7, e o relatório dos valores. */
export function BatchRuns({ predictions }: { predictions: Prediction[] }) {
  const batches = batchesOf(predictions)
  const [picked, setPicked] = useState<string | null>(null)
  const [report, setReport] = useState(false)
  const now = useNow(predictions.some((p) => Boolean(p.request.batch) && isLive(p)))
  const batch = batches.find((b) => b.id === picked) ?? batches[0]
  if (!batch) return null

  const { items } = batch
  const active = items.some(isLive)
  const ok = items.filter((p) => p.state === 'finished').length
  const processed = items.filter((p) => !isLive(p)).length
  const failed = processed - ok
  const running = items.find((p) => p.state === 'running')
  const start = Math.min(...items.map((p) => Date.parse(p.created_at)))
  const ends = items.map((p) => (p.finished_at ? Date.parse(p.finished_at) : 0))
  const elapsedS = ((active ? now : Math.max(...ends, start)) - start) / 1000
  const share = (count: number) => (items.length === 0 ? 0 : (100 * count) / items.length)
  const label = `Lote: ${number.format(processed)} de ${number.format(items.length)} moléculas processadas`

  return (
    <section className="panel run-panel" aria-label="Lote de previsões">
      <SectionHeading eyebrow={active ? 'Lote atual' : 'Último lote'} title={`${number.format(processed)} de ${number.format(items.length)} moléculas`}
        badge={active ? 'Em execução' : 'Concluído'}>
        Uma por vez, na ordem da lista. Moléculas sem PM7 na fila rodam o protocolo 2 aqui na central.
      </SectionHeading>
      {batches.length > 1 && (
        <div className="training-controls">
          <label>Lote
            <select value={batch.id} onChange={(e) => { setPicked(e.target.value); setReport(false) }}>
              {batches.map((b) => (
                <option key={b.id} value={b.id}>{new Date(b.items[0].created_at).toLocaleString('pt-BR', { dateStyle: 'short', timeStyle: 'short' })} · {b.items.length} moléculas</option>
              ))}
            </select>
          </label>
        </div>
      )}
      <div className={`run-bar${active ? ' run-bar--active' : ''}`} role="progressbar" aria-label={label}
        aria-valuemin={0} aria-valuemax={items.length} aria-valuenow={processed}>
        <span className="run-bar__fail" style={{ width: `${share(processed)}%` }} />
        <span className="run-bar__ok" style={{ width: `${share(ok)}%` }} />
        <b>{percent.format(share(processed))}%</b>
      </div>
      <dl className="run-stats">
        <div><dt>Decorrido</dt><dd>{formatDuration(Math.max(0, elapsedS))}</dd></div>
        <div><dt>Restantes</dt><dd>{number.format(items.length - processed)}</dd></div>
        <div><dt>Concluídas</dt><dd>{number.format(ok)}</dd></div>
        <div><dt>Falhas</dt><dd>{processed === 0 ? '—' : number.format(failed)}</dd></div>
      </dl>
      {running && <p role="status">Agora: <strong>{running.request.name ?? running.request.smiles}</strong> · {running.phase}…</p>}
      <div className="training-controls">
        <button type="button" className="ghost-button" disabled={ok === 0} onClick={() => setReport((shown) => !shown)}>
          {report ? 'Esconder relatório' : 'Gerar relatório'}
        </button>
        {report && <button type="button" className="ghost-button" onClick={() => download(items, batch.id)}>Baixar CSV</button>}
      </div>
      {report && <Report items={items} />}
    </section>
  )
}

function Report({ items }: { items: Prediction[] }) {
  const rows = reportRows(items)
  const comparisons = expComparisons(rows)
  const byRow = new Map(comparisons.map((c) => [c.row, c]))
  const summary = expSummary(comparisons)
  const finished = rows.filter((r) => r.predicted !== null).length
  const parity: ParityDatum[] = comparisons.flatMap((c) => [
    { x: c.row.exp as number, y: c.row.pm7 as number, id: c.row.name || c.row.smiles, detail: 'PM7 (protocolo 2)', group: 0 },
    { x: c.row.exp as number, y: c.row.predicted as number, id: c.row.name || c.row.smiles, detail: 'Previsto (PM7 + Δ)', group: 1, marker: 'triangle' as const },
  ])
  return (
    <>
      {summary ? <ExpSummaryBlock summary={summary} skipped={finished - summary.n} /> : (
        <p className="train-note">Nenhuma molécula concluída tem valor experimental: não há como medir o desvio.</p>
      )}
      {summary && (
        <>
          <h3>Desvio de cada molécula em relação ao experimental</h3>
          <LegendRow items={[{ label: 'PM7 − EXP', color: series[0] }, { label: 'Previsto − EXP', color: series[1] }, { label: `±${CHEMICAL_ACCURACY} kcal/mol`, marker: 'dash' }]} />
          <DeviationChart band={CHEMICAL_ACCURACY} data={comparisons.map((c) => ({ name: c.row.name || c.row.smiles, pm7: c.pm7Error, predicted: c.predictedError }))} />
          <h3>Calculado × experimental</h3>
          <LegendRow items={[{ label: 'PM7', color: series[0] }, { label: 'Previsto', color: series[1], marker: 'triangle' }, { label: 'y = x', marker: 'line' }, { label: `±${CHEMICAL_ACCURACY} kcal/mol`, marker: 'dash' }]} />
          <ParityChart data={parity} xName="EXP" yName="Calculado" band={CHEMICAL_ACCURACY} groups={[
            { label: 'PM7', color: series[0], match: (d) => d.group === 0 },
            { label: 'Previsto', color: series[1], marker: 'triangle', match: (d) => d.group === 1 },
          ]} />
        </>
      )}
      <h3>Valores brutos</h3>
      <p className="train-note">ΔHf a 298 K em kcal/mol. PM7 = valor do protocolo 2; Previsto = PM7 + Δ do modelo. Desvios com sinal: valor − EXP. Variação do |erro| = |Previsto − EXP| − |PM7 − EXP| (negativa: a correção aproximou do experimental).</p>
      <div className="model-table__scroll">
        <table className="model-table">
          <thead><tr><th>Molécula</th><th>Átomos pesados</th><th>PM7</th><th>Origem do PM7</th><th>Δ</th><th>Previsto</th><th>EXP</th><th>PM7 − EXP</th><th>Previsto − EXP</th><th>Variação do |erro|</th><th>Resultado</th></tr></thead>
          <tbody>
            {rows.map((r, i) => {
              const c = byRow.get(r)
              return (
                <tr key={`${r.smiles}-${i}`}>
                  <td>{r.name} <code>{r.smiles}</code>{r.state !== 'finished' && ` · ${r.state === 'failed' ? 'falhou' : r.state === 'cancelled' ? 'cancelada' : 'em andamento'}`}</td>
                  <td>{r.nheavy ?? '—'}</td>
                  <td>{cell(r.pm7)}</td>
                  <td>{r.source || '—'}</td>
                  <td>{cell(r.delta)}</td>
                  <td><strong>{cell(r.predicted)}</strong></td>
                  <td>{cell(r.exp)}</td>
                  <td>{cell(diff(r.pm7, r.exp))}</td>
                  <td><strong>{cell(diff(r.predicted, r.exp))}</strong></td>
                  <td>{c ? formatSigned(c.change) : '—'}</td>
                  <td>{c ? outcomeLabel[c.outcome] : r.predicted !== null ? 'sem EXP' : '—'}</td>
                </tr>
              )
            })}
          </tbody>
        </table>
      </div>
    </>
  )
}

const outcomeLabel: Record<Outcome, string> = { melhorou: '▼ erro diminuiu', piorou: '▲ erro aumentou', igual: '= igual' }

function ExpSummaryBlock({ summary, skipped }: { summary: ExpSummary; skipped: number }) {
  const { pm7, predicted } = summary
  const maeChange = predicted.mae - pm7.mae
  const relative = pm7.mae === 0 ? null : (100 * maeChange) / pm7.mae
  const verdict = outcomeOf(maeChange)
  const metrics: { label: string; pm7: number; predicted: number; signed?: boolean }[] = [
    { label: 'Erro absoluto médio (MAE)', pm7: pm7.mae, predicted: predicted.mae },
    { label: 'Erro médio com sinal (viés)', pm7: pm7.bias, predicted: predicted.bias, signed: true },
    { label: 'RMSE', pm7: pm7.rmse, predicted: predicted.rmse },
    { label: 'Maior |erro|', pm7: pm7.maxAbs, predicted: predicted.maxAbs },
    { label: 'Soma dos |erros|', pm7: pm7.sumAbs, predicted: predicted.sumAbs },
  ]
  return (
    <>
      <p role="status">
        Referência: experimental. Em {number.format(summary.n)} moléculas, a correção{' '}
        <strong>{verdict === 'igual' ? 'não mudou o erro médio' : `${verdict === 'melhorou' ? 'diminuiu' : 'aumentou'} o erro médio em ${two.format(Math.abs(maeChange))} kcal/mol`}</strong>
        {verdict !== 'igual' && relative !== null && ` (${percent.format(Math.abs(relative))}%)`}: MAE de {two.format(pm7.mae)} (PM7) para {two.format(predicted.mae)} (previsto).
        {skipped > 0 && ` ${number.format(skipped)} concluída(s) sem EXP ficam de fora das contas.`}
      </p>
      <dl className="run-stats" aria-label="Desvio em relação ao experimental">
        <div><dt>MAE PM7 × EXP</dt><dd>{two.format(pm7.mae)}</dd><small>{summary.n} moléculas</small></div>
        <div><dt>MAE Previsto × EXP</dt><dd>{two.format(predicted.mae)}</dd><small>{summary.n} moléculas</small></div>
        <div><dt>Erro diminuiu</dt><dd>{number.format(summary.improved)}</dd><small>−{two.format(summary.gained)} kcal/mol somados</small></div>
        <div><dt>Erro aumentou</dt><dd>{number.format(summary.worsened)}</dd><small>+{two.format(summary.lost)} kcal/mol somados</small></div>
      </dl>
      <div className="model-table__scroll">
        <table className="model-table" aria-label="PM7 e previsto contra o experimental">
          <thead><tr><th>Contra o EXP (kcal/mol)</th><th>PM7</th><th>Previsto (PM7 + Δ)</th><th>Previsto − PM7</th></tr></thead>
          <tbody>
            {metrics.map((m) => (
              <tr key={m.label}>
                <td>{m.label}</td>
                <td>{m.signed ? formatSigned(m.pm7) : two.format(m.pm7)}</td>
                <td><strong>{m.signed ? formatSigned(m.predicted) : two.format(m.predicted)}</strong></td>
                <td>{formatSigned(m.predicted - m.pm7)}</td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>
    </>
  )
}

function download(items: Prediction[], batchId: string) {
  const url = URL.createObjectURL(new Blob([reportCsv(items)], { type: 'text/csv;charset=utf-8' }))
  const link = document.createElement('a')
  link.href = url
  link.download = `previsoes_${batchId}.csv`
  document.body.append(link)
  link.click()
  link.remove()
  // Revogar na hora pode cancelar o download em alguns navegadores.
  window.setTimeout(() => URL.revokeObjectURL(url), 60_000)
}

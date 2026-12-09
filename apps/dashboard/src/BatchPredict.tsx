import { useState } from 'react'
import { postJson } from './api'
import type { DiagnosedLine, DiagnosedMolecule, ModelName, Prediction } from './api'
import { SectionHeading } from './StoryVisuals'
import { formatDuration } from './trainingRun'
import { useNow } from './useNow'
import { cell, diff, mae, reportCsv, reportRows } from './batchReport'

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
            {number.format(chosen.length - toCompute)} com PM7 reaproveitado da fila · {number.format(toCompute)} a calcular (protocolo 2, aqui na central) · {number.format(rows.length - chosen.length)} de fora
          </p>
          <div className="model-table__scroll">
            <table className="model-table">
              <thead><tr><th>Linha</th><th>Entrada</th><th>Molécula</th><th>PM7 na fila</th><th>O que fazer</th></tr></thead>
              <tbody>
                {rows.map((row, index) => (
                  <tr key={row.diagnosis.line}>
                    <td>{row.diagnosis.line}</td>
                    <td>{row.diagnosis.text}</td>
                    <td><MoleculeCell row={row} onPick={(molecule) => update(index, { molecule })} /></td>
                    <td>{row.molecule?.h298_pm7 == null ? '—' : `${two.format(row.molecule.h298_pm7)} (${row.molecule.mol_id})`}</td>
                    <td>{row.molecule === null ? 'Fica de fora'
                      : row.molecule.h298_pm7 === null ? 'Calcular PM7'
                        : (
                          <select aria-label={`PM7 de ${row.molecule.name ?? row.molecule.smiles}`} value={row.action}
                            onChange={(e) => update(index, { action: e.target.value as Action })}>
                            <option value="keep">Manter o da fila</option>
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
  const summary = [
    { label: 'Previsto × EXP', stat: mae(rows, (r) => r.predicted, (r) => r.exp) },
    { label: 'PM7 × EXP', stat: mae(rows, (r) => r.pm7, (r) => r.exp) },
    { label: 'Previsto × CBS', stat: mae(rows, (r) => r.predicted, (r) => r.cbs) },
    { label: 'CBS × EXP', stat: mae(rows, (r) => r.cbs, (r) => r.exp) },
  ]
  return (
    <>
      <dl className="run-stats" aria-label="Erro absoluto médio">
        {summary.map(({ label, stat }) => (
          <div key={label}><dt>MAE {label}</dt><dd>{stat ? `${two.format(stat.value)}` : '—'}</dd>{stat && <small>{stat.n} moléculas</small>}</div>
        ))}
      </dl>
      <p className="train-note">ΔHf a 298 K em kcal/mol. Previsto = PM7 + Δ do modelo. Diferenças com sinal: valor − referência.</p>
      <div className="model-table__scroll">
        <table className="model-table">
          <thead><tr><th>Molécula</th><th>Átomos pesados</th><th>PM7</th><th>Origem do PM7</th><th>Δ</th><th>Previsto</th><th>CBS</th><th>EXP</th><th>Previsto − EXP</th><th>PM7 − EXP</th><th>Previsto − CBS</th></tr></thead>
          <tbody>
            {rows.map((r, i) => (
              <tr key={`${r.smiles}-${i}`}>
                <td>{r.name} <code>{r.smiles}</code>{r.state !== 'finished' && ` · ${r.state === 'failed' ? 'falhou' : r.state === 'cancelled' ? 'cancelada' : 'em andamento'}`}</td>
                <td>{r.nheavy ?? '—'}</td>
                <td>{cell(r.pm7)}</td>
                <td>{r.source || '—'}</td>
                <td>{cell(r.delta)}</td>
                <td><strong>{cell(r.predicted)}</strong></td>
                <td>{cell(r.cbs)}</td>
                <td>{cell(r.exp)}</td>
                <td>{cell(diff(r.predicted, r.exp))}</td>
                <td>{cell(diff(r.pm7, r.exp))}</td>
                <td>{cell(diff(r.predicted, r.cbs))}</td>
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

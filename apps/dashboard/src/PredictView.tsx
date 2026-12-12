import { useState } from 'react'
import { postJson } from './api'
import type { ModelName, ModelOverview, ModelRun, Prediction, ResolvedMolecule, ResolveResponse } from './api'
import { PageHero, SectionHeading } from './StoryVisuals'
import { useApi } from './useApi'
import { BatchForm, BatchRuns } from './BatchPredict'

const POLL_MS = 3000
const two = new Intl.NumberFormat('pt-BR', { minimumFractionDigits: 2, maximumFractionDigits: 2 })
const MODEL_LABEL: Record<ModelName, string> = { krr: 'KRR', xgb: 'XGBoost', ensemble: 'Conjunto' }
const STATE_LABEL: Record<Prediction['state'], string> = {
  queued: 'Na fila', running: 'Em execução', finished: 'Concluída', failed: 'Falhou', cancelled: 'Cancelada', stale: 'Interrompida sem aviso',
}
const live = (p: Prediction) => p.state === 'queued' || p.state === 'running'
const when = (iso: string) => new Date(iso).toLocaleString('pt-BR', { dateStyle: 'short', timeStyle: 'short' })
const label = (m: ResolvedMolecule) => `${m.name ?? m.smiles}${m.cid ? ` · CID ${m.cid}` : ''}`

interface Choice { runId: string; model: ModelName }

/** Prever ΔH: nome → identidade → PM7 (fila ou protocolo 2) → correção do modelo escolhido. */
export function PredictView() {
  const models = useApi<ModelOverview>('/api/model/overview')
  const history = useApi<Prediction[]>('/api/predict/runs', { pollMs: POLL_MS })
  const predictions = history.state.status === 'ready' ? history.state.data : []
  const running = predictions.find((p) => p.state === 'running')
  // The API lists newest first; the queue runs oldest first.
  const queued = predictions.filter((p) => p.state === 'queued').reverse()

  return (
    <div className="view">
      <PageHero
        variant="control" eyebrow="Prever ΔH · Grimperium" title="Preveja uma molécula" accent="pelo nome."
        lead="Dê o nome, o SMILES ou uma lista. Se a molécula já foi calculada no protocolo 2, o PM7 é reaproveitado; senão o protocolo roda aqui na central. O modelo escolhido soma a correção Δ ao PM7. As previsões entram numa fila e rodam uma por vez."
      />
      {models.state.status === 'loading' && <p role="status" className="loading-state">Carregando modelos…</p>}
      {models.state.status === 'error' && <p role="alert" className="error-state">{models.state.message}</p>}
      {models.state.status === 'ready' && (
        <RequestPanel runs={models.state.data.runs} queueBusy={running !== undefined || queued.length > 0} onStarted={history.refresh} />
      )}
      {running && <ActivePanel prediction={running} onChanged={history.refresh} />}
      <BatchRuns predictions={predictions} />
      {queued.length > 0 && <QueuePanel predictions={queued} onChanged={history.refresh} />}
      {predictions.some((p) => !live(p)) && <HistoryPanel predictions={predictions.filter((p) => !live(p))} />}
    </div>
  )
}

function RequestPanel({ runs, queueBusy, onStarted }: { runs: ModelRun[]; queueBusy: boolean; onStarted: () => void }) {
  const trained = runs.filter((run) => run.state === 'finished' && run.results.length > 0)
  const [kind, setKind] = useState<'name' | 'smiles' | 'list'>('name')
  const [value, setValue] = useState('')
  const [resolved, setResolved] = useState<ResolveResponse | null>(null)
  const [molecule, setMolecule] = useState<ResolvedMolecule | null>(null)
  const [picked, setPicked] = useState<Choice | null>(null)
  const [busy, setBusy] = useState(false)
  const [error, setError] = useState<string | null>(null)
  const first = trained[0]
  const choice = picked ?? (first ? { runId: first.id, model: first.results.some((r) => r.model === 'ensemble') ? 'ensemble' : first.results[0].model } : null)

  const run = async <T,>(work: () => Promise<T>) => {
    setBusy(true)
    setError(null)
    try { return await work() } catch (failure) {
      setError(String(failure instanceof Error ? failure.message : failure))
      return null
    } finally { setBusy(false) }
  }
  const resolve = () => void run(async () => {
    setMolecule(null)
    const response = await postJson<ResolveResponse>('/api/predict/resolve', { value: value.trim(), kind })
    setResolved(response)
    setMolecule(response.molecule)
  })
  const start = () => molecule && choice && void run(async () => {
    await postJson<Prediction>('/api/predict/runs', {
      smiles: molecule.smiles, name: molecule.name ?? (kind === 'name' ? value.trim() : null),
      charge: molecule.charge, multiplicity: molecule.multiplicity, model_run_id: choice.runId, model: choice.model,
    })
    onStarted()
  })

  if (trained.length === 0) {
    return (
      <section className="panel" aria-label="Pedir previsão">
        <SectionHeading eyebrow="Modelo" title="Nenhum modelo treinado">Treine um modelo na aba Treinar modelo antes de prever.</SectionHeading>
      </section>
    )
  }
  return (
    <section className="panel" aria-label="Pedir previsão">
      <SectionHeading eyebrow="Molécula" title="Qual molécula prever">O nome é consultado no PubChem; o SMILES só é validado aqui.</SectionHeading>
      <div className="training-controls">
        <label>Entrada
          <select value={kind} onChange={(e) => { setKind(e.target.value as 'name' | 'smiles' | 'list'); setResolved(null); setMolecule(null) }}>
            <option value="name">Nome</option>
            <option value="smiles">SMILES</option>
            <option value="list">Lista ou arquivo</option>
          </select>
        </label>
        <label>Modelo
          <select value={choice ? `${choice.runId}|${choice.model}` : ''} onChange={(e) => {
            const [runId, model] = e.target.value.split('|')
            setPicked({ runId, model: model as ModelName })
          }}>
            {trained.flatMap((r) => r.results.map((result) => (
              <option key={`${r.id}|${result.model}`} value={`${r.id}|${result.model}`}>
                {when(r.created_at)} · {MODEL_LABEL[result.model]} · MAE {two.format(result.test.mae)}{result.gate.passed ? ' · aprovado' : ''}
              </option>
            )))}
          </select>
        </label>
        {kind !== 'list' && <>
        <label>{kind === 'name' ? 'Nome da molécula' : 'SMILES'}
          <input value={value} maxLength={300} placeholder={kind === 'name' ? 'Ex.: furano' : 'Ex.: c1ccoc1'}
            onChange={(e) => { setValue(e.target.value); setResolved(null); setMolecule(null) }}
            onKeyDown={(e) => { if (e.key === 'Enter' && value.trim()) resolve() }} />
        </label>
        <button type="button" className="ghost-button" disabled={busy || value.trim() === ''} onClick={resolve}>Buscar</button>
        </>}
      </div>
      {kind === 'list' && choice && <BatchForm runId={choice.runId} model={choice.model} onQueued={onStarted} />}
      {resolved && !resolved.molecule && resolved.candidates.length === 0 && (
        <p role="alert" className="error-state">{resolved.message ?? 'Molécula não encontrada.'}</p>
      )}
      {resolved && resolved.candidates.length > 0 && (
        <fieldset className="model-picker">
          <legend>Estruturas diferentes para este nome: escolha uma</legend>
          {resolved.candidates.map((c) => (
            <label key={c.smiles}>
              <input type="radio" name="candidate" checked={molecule?.smiles === c.smiles} onChange={() => setMolecule(c)} />
              <span>{label(c)}<small><code>{c.smiles}</code></small></span>
            </label>
          ))}
        </fieldset>
      )}
      {molecule && (
        <p role="status">Molécula: <strong>{label(molecule)}</strong> · <code>{molecule.smiles}</code>
          {molecule.charge !== 0 && ` · carga ${molecule.charge}`}</p>
      )}
      {kind !== 'list' && <div className="training-controls">
        <button type="button" className="primary-button" disabled={busy || !molecule || !choice} onClick={start}>Prever ΔH</button>
      </div>}
      {queueBusy && <p className="train-note">Há previsões em andamento: as novas entram no fim da fila.</p>}
      {error && <p role="alert" className="error-state">{error}</p>}
    </section>
  )
}

function ActivePanel({ prediction, onChanged }: { prediction: Prediction; onChanged: () => void }) {
  const [error, setError] = useState<string | null>(null)
  const cancel = () => void postJson<Prediction>(`/api/predict/runs/${prediction.id}/cancel`).then(onChanged, (f: unknown) => setError(String(f instanceof Error ? f.message : f)))
  return (
    <section className="panel" aria-label="Previsão em execução">
      <SectionHeading eyebrow="Em execução" title={prediction.request.name ?? prediction.request.smiles} badge={STATE_LABEL[prediction.state]}>
        Uma molécula fora da fila roda o protocolo 2 inteiro (CREST + PM7): pode levar horas.
      </SectionHeading>
      <p role="status">{prediction.phase}…</p>
      <div className="training-controls"><button type="button" className="ghost-button" onClick={cancel}>Cancelar</button></div>
      {error && <p role="alert" className="error-state">{error}</p>}
    </section>
  )
}

function QueuePanel({ predictions, onChanged }: { predictions: Prediction[]; onChanged: () => void }) {
  const [error, setError] = useState<string | null>(null)
  const cancel = (id: string) => void postJson<Prediction>(`/api/predict/runs/${id}/cancel`).then(onChanged, (f: unknown) => setError(String(f instanceof Error ? f.message : f)))
  return (
    <section className="panel" aria-label="Fila de previsões">
      <SectionHeading eyebrow="Fila" title={`${predictions.length} ${predictions.length === 1 ? 'previsão esperando' : 'previsões esperando'}`}>Rodam na ordem abaixo, uma por vez.</SectionHeading>
      <ol className="prediction-queue">
        {predictions.map((p) => (
          <li key={p.id}>
            {p.request.name ?? ''} <code>{p.request.smiles}</code> · {MODEL_LABEL[p.request.model]}
            {' '}<button type="button" className="ghost-button" onClick={() => cancel(p.id)}>Tirar da fila</button>
          </li>
        ))}
      </ol>
      {error && <p role="alert" className="error-state">{error}</p>}
    </section>
  )
}

function HistoryPanel({ predictions }: { predictions: Prediction[] }) {
  return (
    <section className="panel" aria-label="Previsões">
      <SectionHeading eyebrow="Resultados" title="Previsões feitas">ΔHf a 298 K, em kcal/mol. Previsto = PM7 + Δ do modelo.</SectionHeading>
      <div className="model-table__scroll">
        <table className="model-table">
          <thead><tr><th>Quando</th><th>Molécula</th><th>Modelo</th><th>PM7</th><th>Δ</th><th>Previsto</th><th>CBS</th><th>EXP</th><th>Observações</th></tr></thead>
          <tbody>
            {predictions.map((p) => p.result === null ? (
              <tr key={p.id}><td>{when(p.created_at)}</td><td>{p.request.name ?? <code>{p.request.smiles}</code>}</td><td colSpan={7}>{STATE_LABEL[p.state]}{p.message && `: ${p.message}`}</td></tr>
            ) : (
              <tr key={p.id}>
                <td>{when(p.created_at)}</td>
                <td>{p.request.name ?? ''} <code>{p.request.smiles}</code></td>
                <td>{MODEL_LABEL[p.request.model]}</td>
                <td>{two.format(p.result.h298_pm7)}</td>
                <td>{two.format(p.result.delta)}</td>
                <td><strong>{two.format(p.result.h298_predicted)}</strong></td>
                <td>{p.result.h298_cbs === null ? '—' : two.format(p.result.h298_cbs)}</td>
                <td>{typeof p.result.h298_exp === 'number' ? two.format(p.result.h298_exp) : '—'}</td>
                <td>{notes(p).join(' · ')}</td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>
    </section>
  )
}

function notes(p: Prediction): string[] {
  const r = p.result
  if (!r) return []
  return [
    r.source === 'fila' ? `PM7 da fila (${r.mol_id})` : r.source === 'previsao' ? 'PM7 de previsão anterior (sem CREST/MOPAC)' : 'PM7 calculado agora',
    ...(r.in_training ? ['molécula do treino: previsão dentro da amostra'] : []),
    ...(r.out_of_range ? [`${r.nheavy} átomos pesados: fora da faixa do treino`] : []),
    ...(r.descriptors_missing ? ['sem descritores MOPAC (imputados)'] : []),
    ...(r.exp_source ? [`EXP: ${r.exp_source}`] : []),
    ...(r.exp_conflict ? ['EXP com conflito entre fontes'] : []),
  ]
}

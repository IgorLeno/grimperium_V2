import { useState } from 'react'
import { LegendRow, ParityChart, SizeErrorChart } from './Charts'
import { postJson } from './api'
import type { ModelMetrics, ModelName, ModelOverview, ModelReadiness, ModelResult, ModelRun, ModelRunDetails } from './api'
import { PageHero, SectionHeading } from './StoryVisuals'
import { series } from './theme'
import { useApi } from './useApi'

const POLL_MS = 3000
const WORST_SIZE = 5
const number = new Intl.NumberFormat('pt-BR')
const two = new Intl.NumberFormat('pt-BR', { minimumFractionDigits: 2, maximumFractionDigits: 2 })
const four = new Intl.NumberFormat('pt-BR', { minimumFractionDigits: 4, maximumFractionDigits: 4 })

const MODELS: { key: ModelName; label: string; text: string }[] = [
  { key: 'krr', label: 'KRR', text: 'Similaridade suave entre moléculas.' },
  { key: 'xgb', label: 'XGBoost', text: 'Interações não lineares entre descritores.' },
  { key: 'ensemble', label: 'Conjunto', text: 'Média ponderada de KRR e XGBoost.' },
]
const MODEL_LABEL: Record<ModelName, string> = { krr: 'KRR', xgb: 'XGBoost', ensemble: 'Conjunto' }
const STATE_LABEL: Record<ModelRun['state'], string> = {
  queued: 'Na fila', running: 'Em execução', finished: 'Concluído', failed: 'Falhou', cancelled: 'Cancelado', stale: 'Interrompido sem aviso',
}
const METRIC_LABEL: Record<string, string> = { mae: 'MAE', r2: 'R²', rmse: 'RMSE' }

const live = (run: ModelRun) => run.state === 'queued' || run.state === 'running'
const when = (iso: string) => new Date(iso).toLocaleString('pt-BR', { dateStyle: 'short', timeStyle: 'short' })

const STEPS = [
  { title: 'Selecionar dados', text: 'Entram moléculas concluídas no protocolo 2, com mínimo verificado e uma só assinatura de protocolo.' },
  { title: 'Calcular o Δ', text: 'Δ = ΔHf CBS − ΔHf PM7. O modelo aprende o erro do PM7, não a energia inteira.' },
  { title: 'Ajustar os modelos', text: 'KRR, XGBoost e a média ponderada dos dois, sobre o mesmo treino.' },
  { title: 'Avaliar no teste', text: 'Estatísticas calculadas só em moléculas que o modelo nunca viu, com o pré-processamento ajustado apenas no treino.' },
  { title: 'Portão de qualidade', text: 'O modelo só é aprovado se MAE ≤ 3,5 kcal/mol, R² ≥ 0,97 e RMSE ≤ 5,0 kcal/mol.' },
]

interface Selection { runId: string; model: ModelName }

export function TrainView() {
  const { state, reload, refresh } = useApi<ModelOverview>('/api/model/overview', { pollMs: POLL_MS })
  const [picked, setPicked] = useState<Selection | null>(null)
  const runs = state.status === 'ready' ? state.data.runs : []
  const newest = runs.find((run) => run.results.length > 0)
  const selection = picked ?? (newest ? { runId: newest.id, model: bestModel(newest) } : null)

  return (
    <div className="view">
      <PageHero
        variant="control" eyebrow="Treinar modelo · Delta Learning" title="Ensine a IA a corrigir" accent="o cálculo rápido."
        lead="Escolha os modelos, treine com as moléculas já calculadas no protocolo 2 e compare o resultado contra o PM7 puro em moléculas que o modelo nunca viu."
      />
      {state.status === 'loading' && <p role="status" className="loading-state">Carregando dados do treino…</p>}
      {state.status === 'error' && (
        <p role="alert" className="error-state">{state.message} <button type="button" onClick={reload}>Tentar de novo</button></p>
      )}
      {state.status === 'ready' && (
        <>
          <DataPanel readiness={state.data.readiness} />
          <ControlPanel overview={state.data} onChanged={() => { setPicked(null); refresh() }} />
          {runs.length > 0 && <HistoryPanel runs={runs} selection={selection} onSelect={setPicked} />}
          {selection && <ResultPanel key={`${selection.runId}-${selection.model}`} selection={selection} />}
        </>
      )}
      <section className="panel" aria-label="Etapas do treino">
        <SectionHeading eyebrow="Como o treino funciona" title="Cinco etapas, sem vazamento de dados" />
        <ol className="train-steps">
          {STEPS.map((step, index) => (
            <li key={step.title}><span aria-hidden="true">{index + 1}</span><div><strong>{step.title}</strong><p>{step.text}</p></div></li>
          ))}
        </ol>
      </section>
    </div>
  )
}

function bestModel(run: ModelRun): ModelName {
  return run.results.reduce((best, result) => (result.test.mae < best.test.mae ? result : best)).model
}

function DataPanel({ readiness }: { readiness: ModelReadiness }) {
  const { usable, train, test, nheavy_min: low, nheavy_max: high, domain_nheavy_max: domain } = readiness
  return (
    <section className="panel" aria-label="Dados do treino">
      <SectionHeading eyebrow="Dados" title={`${number.format(usable)} moléculas prontas para treinar`}>
        Só entram moléculas concluídas no protocolo 2, com mínimo verificado. Cada molécula fica sempre do mesmo lado da divisão, definida pelo seu identificador.
      </SectionHeading>
      <dl className="run-stats">
        <div><dt>Treino</dt><dd>{number.format(train)}</dd></div>
        <div><dt>Teste</dt><dd>{number.format(test)}</dd></div>
        <div><dt>Átomos pesados</dt><dd>{low === null ? '—' : `${low} a ${high}`}</dd></div>
        <div><dt>Descritores prontos</dt><dd>{number.format(readiness.descriptors_ready)}</dd></div>
      </dl>
      {readiness.descriptors_ready < usable && (
        <p className="train-note">Os descritores MOPAC que faltam são calculados no início do treino, a partir das geometrias finais.</p>
      )}
      {readiness.descriptors_failed > 0 && (
        <p className="train-note">{number.format(readiness.descriptors_failed)} moléculas sem descritores: entram com valores imputados.</p>
      )}
      {readiness.other_signatures > 0 && (
        <p className="train-note">{number.format(readiness.other_signatures)} moléculas de outra assinatura de protocolo ficaram de fora.</p>
      )}
      {high !== null && high < domain && (
        <p role="status" className="cpu-budget cpu-budget--over">
          Atenção: os dados vão só até {high} átomos pesados e a referência chega a {domain}. As métricas valem para este tamanho e não indicam desempenho em moléculas maiores.
        </p>
      )}
      {!readiness.can_train && <p role="status">São necessárias {readiness.min_molecules} moléculas para treinar.</p>}
    </section>
  )
}

function ControlPanel({ overview, onChanged }: { overview: ModelOverview; onChanged: () => void }) {
  const [chosen, setChosen] = useState<ModelName[]>(['krr', 'xgb', 'ensemble'])
  const [shareKrr, setShareKrr] = useState(50)
  const [busy, setBusy] = useState(false)
  const [error, setError] = useState<string | null>(null)
  const active = overview.runs.find(live)

  const act = async (path: string, body?: unknown) => {
    setBusy(true)
    setError(null)
    try {
      await postJson<ModelRun>(path, body)
      onChanged()
    } catch (failure) {
      setError(String(failure instanceof Error ? failure.message : failure))
    } finally {
      setBusy(false)
    }
  }
  const toggle = (key: ModelName) => setChosen((current) => current.includes(key) ? current.filter((m) => m !== key) : [...current, key])
  const ordered = MODELS.map((m) => m.key).filter((key) => chosen.includes(key))

  return (
    <section className="panel" aria-label="Configurar treino">
      <SectionHeading eyebrow="Configurar" title="Quais modelos treinar" badge={active ? STATE_LABEL[active.state] : undefined}>
        Todos usam o mesmo treino e o mesmo teste, então os resultados são comparáveis.
      </SectionHeading>
      <fieldset className="model-picker" disabled={active !== undefined}>
        <legend>Modelos</legend>
        {MODELS.map((model) => (
          <label key={model.key}>
            <input type="checkbox" checked={chosen.includes(model.key)} onChange={() => toggle(model.key)} />
            <span>{model.label}<small>{model.text}</small></span>
          </label>
        ))}
      </fieldset>
      {chosen.includes('ensemble') && (
        <label className="model-weight">Peso no conjunto: KRR {shareKrr}% · XGBoost {100 - shareKrr}%
          <input type="range" min={5} max={95} step={5} value={shareKrr} disabled={active !== undefined} onChange={(e) => setShareKrr(Number(e.target.value))} />
        </label>
      )}
      <div className="training-controls">
        <button type="button" className="primary-button" disabled={busy || active !== undefined || ordered.length === 0 || !overview.readiness.can_train}
          onClick={() => void act('/api/model/runs', { models: ordered, w_krr: shareKrr / 100 })}>Treinar</button>
        {active && <button type="button" className="ghost-button" disabled={busy} onClick={() => void act(`/api/model/runs/${active.id}/cancel`)}>Cancelar</button>}
      </div>
      {active && <p role="status">{active.phase}…</p>}
      {error && <p role="alert" className="error-state">{error}</p>}
    </section>
  )
}

function HistoryPanel({ runs, selection, onSelect }: { runs: ModelRun[]; selection: Selection | null; onSelect: (selection: Selection) => void }) {
  return (
    <section className="panel" aria-label="Rodadas de treino">
      <SectionHeading eyebrow="Histórico" title="Comparar rodadas">Métricas no conjunto de teste, em kcal/mol. Escolha uma linha para ver os detalhes.</SectionHeading>
      <div className="model-table__scroll">
        <table className="model-table">
          <thead><tr><th>Rodada</th><th>Modelo</th><th>Moléculas</th><th>MAE</th><th>RMSE</th><th>R²</th><th>Portão</th></tr></thead>
          <tbody>
            {runs.map((run) => run.results.length === 0 ? (
              <tr key={run.id}><td>{when(run.created_at)}</td><td colSpan={6}>{STATE_LABEL[run.state]}{run.message && `: ${run.message}`}</td></tr>
            ) : (
              <RunRows key={run.id} run={run} selection={selection} onSelect={onSelect} />
            ))}
          </tbody>
        </table>
      </div>
    </section>
  )
}

function RunRows({ run, selection, onSelect }: { run: ModelRun; selection: Selection | null; onSelect: (selection: Selection) => void }) {
  return (
    <>
      {run.baseline_pm7 && (
        <tr><td>{when(run.created_at)}</td><td>PM7 puro</td><td>{number.format(run.dataset?.n_total ?? 0)}</td><Metrics metrics={run.baseline_pm7} /><td>—</td></tr>
      )}
      {run.results.map((result) => (
        <tr key={result.model} aria-current={selection?.runId === run.id && selection.model === result.model}>
          <td />
          <td><button type="button" onClick={() => onSelect({ runId: run.id, model: result.model })}>{modelName(result)}</button></td>
          <td />
          <Metrics metrics={result.test} />
          <td>{result.gate.passed ? '✓ Aprovado' : '✗ Reprovado'}</td>
        </tr>
      ))}
    </>
  )
}

function modelName(result: ModelResult): string {
  const name = MODEL_LABEL[result.model]
  return result.model === 'ensemble' ? `${name} (${Math.round(result.w_krr * 100)}/${Math.round(result.w_xgb * 100)})` : name
}

function Metrics({ metrics }: { metrics: ModelMetrics }) {
  return <><td>{two.format(metrics.mae)}</td><td>{two.format(metrics.rmse)}</td><td>{four.format(metrics.r2)}</td></>
}

function ResultPanel({ selection }: { selection: Selection }) {
  const { state } = useApi<ModelRunDetails>(`/api/model/runs/${selection.runId}`)
  if (state.status === 'loading') return <p role="status" className="loading-state">Carregando resultado…</p>
  if (state.status === 'error') return <p role="alert" className="error-state">{state.message}</p>
  const { run, details } = state.data
  const result = run.results.find((r) => r.model === selection.model)
  const detail = details[selection.model]
  if (!result || !detail || !run.dataset) return null
  const baseline = run.baseline_pm7
  const gain = baseline ? 100 * (1 - result.test.mae / baseline.mae) : null
  const parity = detail.points.map((point) => ({ x: point.cbs, y: point.predicted, id: point.mol_id, detail: point.smiles, group: 0 }))
  const worst = [...detail.points].sort((a, b) => Math.abs(b.predicted - b.cbs) - Math.abs(a.predicted - a.cbs)).slice(0, WORST_SIZE)

  return (
    <section className="panel" aria-label="Resultado do modelo">
      <SectionHeading eyebrow={`Resultado · ${when(run.created_at)}`} title={modelName(result)} badge={result.gate.passed ? 'Aprovado no portão' : 'Reprovado no portão'}>
        {number.format(run.dataset.n_train)} moléculas de treino, {number.format(run.dataset.n_test)} de teste, {run.dataset.n_features} descritores ({run.dataset.feature_schema_id}). Assinatura {run.dataset.signature.slice(0, 12)}.
      </SectionHeading>
      <dl className="run-stats">
        <div><dt>MAE teste</dt><dd>{two.format(result.test.mae)}</dd></div>
        <div><dt>MAE PM7 puro</dt><dd>{baseline ? two.format(baseline.mae) : '—'}</dd></div>
        <div><dt>Redução do erro</dt><dd>{gain === null ? '—' : `${two.format(gain)}%`}</dd></div>
        <div><dt>MAE treino</dt><dd>{two.format(result.train.mae)}</dd></div>
        <div><dt>Maior erro</dt><dd>{two.format(result.test.max_error)}</dd></div>
      </dl>
      <ul className="gate-list" aria-label="Critérios do portão">
        {result.gate.checks.map((check) => (
          <li key={check.metric}>{check.ok ? '✓' : '✗'} {METRIC_LABEL[check.metric] ?? check.metric} {check.metric === 'r2' ? '≥' : '≤'} {two.format(check.limit)}</li>
        ))}
      </ul>
      <SectionHeading eyebrow="Teste" title="Previsto contra CBS" />
      <ParityChart data={parity} xName="CBS" yName="Previsto" groups={[{ label: 'Moléculas de teste', color: series[0], match: () => true }]} />
      <LegendRow items={[{ label: 'Molécula de teste', color: series[0] }, { label: 'Linha ideal e faixa de ±5 kcal/mol', marker: 'line' }]} />
      <SectionHeading eyebrow="Teste" title="Erro por tamanho da molécula" />
      <SizeErrorChart data={detail.by_nheavy} />
      <SectionHeading eyebrow="Teste" title={`${WORST_SIZE} maiores erros`} />
      <div className="model-table__scroll">
        <table className="model-table">
          <thead><tr><th>Molécula</th><th>SMILES</th><th>CBS</th><th>PM7</th><th>Previsto</th><th>Erro</th></tr></thead>
          <tbody>
            {worst.map((point) => (
              <tr key={point.mol_id}><td>{point.mol_id}</td><td><code>{point.smiles}</code></td><td>{two.format(point.cbs)}</td><td>{two.format(point.pm7)}</td><td>{two.format(point.predicted)}</td><td>{two.format(point.predicted - point.cbs)}</td></tr>
            ))}
          </tbody>
        </table>
      </div>
      <p className="train-note">Arquivo do modelo: <code>{result.artifact}</code></p>
    </section>
  )
}

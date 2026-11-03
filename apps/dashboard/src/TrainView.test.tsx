import { cleanup, fireEvent, render, screen, waitFor } from '@testing-library/react'
import { afterEach, expect, test, vi } from 'vitest'
import { TrainView } from './TrainView'
import type { ModelOverview, ModelRun } from './api'

vi.mock('./Charts', () => ({ ParityChart: () => null, SizeErrorChart: () => null, LegendRow: () => null }))

const metrics = { rmse: 3, mae: 2, r2: 0.99, max_error: 9, mape: 11 }
const gate = { passed: true, checks: [{ metric: 'mae', limit: 3.5, ok: true }] }
const dataset = { n_total: 354, n_train: 299, n_test: 55, signature: 'abcdef123456789', other_signatures: 0, feature_schema_id: 'grimperium_dhf_v2', n_features: 26, nheavy_min: 1, nheavy_max: 6, descriptors_failed_now: 0 }
const finished: ModelRun = {
  id: 'r1', state: 'finished', phase: 'Concluído', message: '', created_at: '2026-11-02T20:00:00+00:00', finished_at: '2026-11-02T20:02:00+00:00',
  request: { models: ['krr'], w_krr: 0.5 }, dataset, baseline_pm7: { ...metrics, mae: 5.5 },
  results: [{ model: 'krr', w_krr: 1, w_xgb: 0, train: metrics, test: metrics, gate, artifact: '/x/krr.joblib' }],
}
const readiness = { finished: 354, usable: 354, descriptors_ready: 0, descriptors_failed: 0, other_signatures: 0, signature: 'abc', train: 299, test: 55, nheavy_min: 1, nheavy_max: 6, min_molecules: 30, domain_nheavy_max: 20, can_train: true }

function json(data: unknown, code = 200): Response {
  return new Response(JSON.stringify(data), { status: code, headers: { 'Content-Type': 'application/json' } })
}

function mock(overview: ModelOverview) {
  const posts: { path: string; body: string }[] = []
  vi.stubGlobal('fetch', vi.fn((input: RequestInfo | URL, init?: RequestInit) => {
    const path = String(input)
    if (init?.method === 'POST') {
      posts.push({ path, body: String(init.body) })
      return Promise.resolve(json(finished))
    }
    if (path === '/api/model/overview') return Promise.resolve(json(overview))
    return Promise.resolve(json({ run: finished, details: { krr: { points: [{ mol_id: 'cbs_1', smiles: 'CC', nheavy: 2, cbs: 1, pm7: 2, predicted: 1.5 }], by_nheavy: [] } } }))
  }))
  return posts
}

afterEach(() => {
  cleanup()
  vi.unstubAllGlobals()
})

test('envia só os modelos marcados, com o peso do conjunto', async () => {
  const posts = mock({ readiness, runs: [] })
  render(<TrainView />)
  fireEvent.click(await screen.findByRole('checkbox', { name: /^KRR/ }))
  fireEvent.click(screen.getByRole('button', { name: 'Treinar' }))
  await waitFor(() => expect(posts).toHaveLength(1))
  expect(posts[0]).toEqual({ path: '/api/model/runs', body: JSON.stringify({ models: ['xgb', 'ensemble'], w_krr: 0.5 }) })
})

test('avisa quando os dados não cobrem o domínio da referência', async () => {
  mock({ readiness, runs: [] })
  render(<TrainView />)
  expect(await screen.findByText(/vão só até 6 átomos pesados/)).toBeTruthy()
})

test('mostra resultado da rodada com a comparação contra PM7', async () => {
  mock({ readiness, runs: [finished] })
  render(<TrainView />)
  expect(await screen.findByText('Aprovado no portão')).toBeTruthy()
  expect(screen.getByText('PM7 puro')).toBeTruthy()
  expect(screen.getByText('cbs_1')).toBeTruthy()
})

test('rodada ativa trava o início e oferece cancelar', async () => {
  const running: ModelRun = { ...finished, id: 'r2', state: 'running', phase: 'Ajustando KRR', results: [] }
  const posts = mock({ readiness, runs: [running] })
  render(<TrainView />)
  expect(await screen.findByText('Ajustando KRR…')).toBeTruthy()
  expect((screen.getByRole('button', { name: 'Treinar' }) as HTMLButtonElement).disabled).toBe(true)
  fireEvent.click(screen.getByRole('button', { name: 'Cancelar' }))
  await waitFor(() => expect(posts[0]?.path).toBe('/api/model/runs/r2/cancel'))
})

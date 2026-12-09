import { cleanup, fireEvent, render, screen, waitFor } from '@testing-library/react'
import { afterEach, expect, test, vi } from 'vitest'
import { PredictView } from './PredictView'
import type { ModelRun, Prediction } from './api'

const metrics = { rmse: 3, mae: 2, r2: 0.99, max_error: 9, mape: 11 }
const gate = { passed: true, checks: [] }
const run: ModelRun = {
  id: 'r1', state: 'finished', phase: 'Concluído', message: '', created_at: '2026-12-08T06:03:32+00:00', finished_at: null,
  request: { models: ['xgb', 'ensemble'], w_krr: 0.5 }, dataset: null, baseline_pm7: null,
  results: [
    { model: 'xgb', w_krr: 0, w_xgb: 1, train: metrics, test: metrics, gate, artifact: 'x' },
    { model: 'ensemble', w_krr: 0.5, w_xgb: 0.5, train: metrics, test: metrics, gate, artifact: 'e' },
  ],
}
const request = { smiles: 'Cc1ccoc1', name: '3-metilfurano', charge: 0, multiplicity: 1, model_run_id: 'r1', model: 'ensemble' as const }
const done: Prediction = {
  id: 'p1', state: 'finished', phase: 'Concluído', message: '', created_at: '2026-12-09T10:00:00+00:00', finished_at: null, request,
  result: { source: 'fila', h298_pm7: -14.66, delta: 2.08, h298_predicted: -12.58, nheavy: 6, mol_id: 'cbs_00002', h298_cbs: -12.64, in_training: true, out_of_range: false, descriptors_missing: false, h298_exp: -12.30, exp_source: 'atct', exp_conflict: false },
}

function json(data: unknown): Response {
  return new Response(JSON.stringify(data), { status: 200, headers: { 'Content-Type': 'application/json' } })
}

function mock(predictions: Prediction[]) {
  const posts: { path: string; body: unknown }[] = []
  vi.stubGlobal('fetch', vi.fn((input: RequestInfo | URL, init?: RequestInit) => {
    const path = String(input)
    if (init?.method === 'POST') {
      posts.push({ path, body: init.body ? JSON.parse(String(init.body)) : null })
      if (path === '/api/predict/resolve') {
        return Promise.resolve(json({ status: 'resolved', message: null, molecule: { smiles: 'c1ccoc1', name: 'furan', charge: 0, multiplicity: 1, cid: 8029 }, candidates: [] }))
      }
      return Promise.resolve(json({ ...done, state: 'queued', result: null }))
    }
    if (path === '/api/model/overview') return Promise.resolve(json({ readiness: {}, runs: [run] }))
    return Promise.resolve(json(predictions))
  }))
  return posts
}

afterEach(() => {
  cleanup()
  vi.unstubAllGlobals()
})

test('busca o nome e pede a previsão com o conjunto da última rodada', async () => {
  const posts = mock([])
  render(<PredictView />)
  fireEvent.change(await screen.findByPlaceholderText('Ex.: furano'), { target: { value: 'furano' } })
  fireEvent.click(screen.getByRole('button', { name: 'Buscar' }))
  expect(await screen.findByText(/furan · CID 8029/)).toBeTruthy()
  fireEvent.click(screen.getByRole('button', { name: 'Prever ΔH' }))
  await waitFor(() => expect(posts).toHaveLength(2))
  expect(posts[0]).toEqual({ path: '/api/predict/resolve', body: { value: 'furano', kind: 'name' } })
  expect(posts[1]).toEqual({ path: '/api/predict/runs', body: { smiles: 'c1ccoc1', name: 'furan', charge: 0, multiplicity: 1, model_run_id: 'r1', model: 'ensemble' } })
})

test('mostra o resultado e avisa quando a molécula estava no treino', async () => {
  mock([done])
  render(<PredictView />)
  expect(await screen.findByText('-12,58')).toBeTruthy()
  expect(screen.getByText(/dentro da amostra/)).toBeTruthy()
  expect(screen.getByRole('columnheader', { name: 'EXP' })).toBeTruthy()
  expect(screen.getByText('-12,30')).toBeTruthy()
  expect(screen.getByText(/EXP: atct/)).toBeTruthy()
})

test('previsão ativa trava o início e oferece cancelar', async () => {
  const posts = mock([{ ...done, state: 'running', phase: 'Rodando o protocolo 2 (CREST + PM7)', result: null }])
  render(<PredictView />)
  expect(await screen.findByText('Rodando o protocolo 2 (CREST + PM7)…')).toBeTruthy()
  expect((screen.getByRole('button', { name: 'Prever ΔH' }) as HTMLButtonElement).disabled).toBe(true)
  fireEvent.click(screen.getByRole('button', { name: 'Cancelar' }))
  await waitFor(() => expect(posts[0]?.path).toBe('/api/predict/runs/p1/cancel'))
})

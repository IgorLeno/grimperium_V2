import { cleanup, fireEvent, render, screen, waitFor } from '@testing-library/react'
import { afterEach, expect, test, vi } from 'vitest'
import { PredictView } from './PredictView'
import { reportCsv } from './batchReport'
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

test('previsão ativa oferece cancelar e a fila mostra quem espera', async () => {
  const posts = mock([
    { ...done, id: 'p3', state: 'queued', phase: 'Na fila', result: null, request: { ...request, name: 'Etanol', smiles: 'CCO' } },
    { ...done, state: 'running', phase: 'Rodando o protocolo 2 (CREST + PM7)', result: null },
  ])
  render(<PredictView />)
  expect(await screen.findByText('Rodando o protocolo 2 (CREST + PM7)…')).toBeTruthy()
  expect(screen.getByText('1 previsão esperando')).toBeTruthy()
  expect(screen.getByText(/as novas entram no fim da fila/)).toBeTruthy()
  fireEvent.click(screen.getByRole('button', { name: 'Cancelar' }))
  await waitFor(() => expect(posts[0]?.path).toBe('/api/predict/runs/p1/cancel'))
  fireEvent.click(screen.getByRole('button', { name: 'Tirar da fila' }))
  await waitFor(() => expect(posts[1]?.path).toBe('/api/predict/runs/p3/cancel'))
})

test('lista: diagnostica, deixa escolher recalcular e enfileira', async () => {
  const posts = mock([])
  const diagnosis = [
    { line: 1, text: 'Ethanol', status: 'resolved', message: null, candidates: [],
      molecule: { smiles: 'CCO', name: 'Ethanol', charge: 0, multiplicity: 1, cid: 702, mol_id: 'cbs_00010', h298_pm7: -56.1 } },
    { line: 2, text: 'Methyl acetate;CC(=O)OC', status: 'resolved', message: null, candidates: [],
      molecule: { smiles: 'CC(=O)OC', name: 'Methyl acetate', charge: 0, multiplicity: 1, cid: null, mol_id: null, h298_pm7: null } },
    { line: 3, text: 'xyzzy', status: 'unresolved', message: 'Não encontrado no PubChem.', candidates: [], molecule: null },
    { line: 4, text: 'Octanoic acid', status: 'resolved', message: null, candidates: [],
      molecule: { smiles: 'CCCCCCCC(=O)O', name: 'Octanoic acid', charge: 0, multiplicity: 1, cid: 379, mol_id: null, h298_pm7: -132.34, pm7_origin: 'previsao' } },
  ]
  const fetchMock = vi.mocked(fetch)
  const base = fetchMock.getMockImplementation()!
  fetchMock.mockImplementation((input, init) => {
    if (String(input) === '/api/predict/diagnose') {
      posts.push({ path: '/api/predict/diagnose', body: JSON.parse(String(init?.body)) })
      return Promise.resolve(json(diagnosis))
    }
    return base(input, init)
  })
  render(<PredictView />)
  fireEvent.change(await screen.findByLabelText('Entrada'), { target: { value: 'list' } })
  fireEvent.change(screen.getByRole('textbox'), { target: { value: 'Ethanol\nMethyl acetate;CC(=O)OC\n\nxyzzy\nOctanoic acid' } })
  fireEvent.click(screen.getByRole('button', { name: 'Diagnosticar 4 linhas' }))
  expect(await screen.findByText(/2 com PM7 já calculado \(fila ou previsão anterior\) · 1 a calcular/)).toBeTruthy()
  expect(screen.getByText('Não encontrado no PubChem.')).toBeTruthy()
  expect(screen.getByText('-132,34 (previsão anterior)')).toBeTruthy()
  fireEvent.change(screen.getByLabelText('PM7 de Ethanol'), { target: { value: 'recalculate' } })
  fireEvent.click(screen.getByRole('button', { name: 'Calcular e prever 3 moléculas' }))
  await waitFor(() => expect(posts).toHaveLength(2))
  expect(posts[0].body).toEqual({ lines: ['Ethanol', 'Methyl acetate;CC(=O)OC', 'xyzzy', 'Octanoic acid'] })
  expect(posts[1]).toEqual({
    path: '/api/predict/batch',
    body: {
      model_run_id: 'r1', model: 'ensemble',
      items: [
        { smiles: 'CCO', name: 'Ethanol', charge: 0, multiplicity: 1, recalculate: true },
        { smiles: 'CC(=O)OC', name: 'Methyl acetate', charge: 0, multiplicity: 1, recalculate: false },
        { smiles: 'CCCCCCCC(=O)O', name: 'Octanoic acid', charge: 0, multiplicity: 1, recalculate: false },
      ],
    },
  })
})

test('lote mostra a rodada e gera o relatório', async () => {
  const batch = { ...request, batch: 'b1' }
  mock([
    { ...done, id: 'p2', request: { ...batch, name: 'Etanol', smiles: 'CCO' }, state: 'running', phase: 'Rodando o protocolo 2 (CREST + PM7)', result: null },
    { ...done, request: batch },
  ])
  render(<PredictView />)
  expect(await screen.findByText('1 de 2 moléculas')).toBeTruthy()
  expect(screen.getByText(/Agora:/)).toBeTruthy()
  fireEvent.click(screen.getByRole('button', { name: 'Gerar relatório' }))
  expect(screen.getByRole('columnheader', { name: 'Previsto − EXP' })).toBeTruthy()
  expect(screen.getByText('-0,28')).toBeTruthy() // -12,58 − (−12,30)
  expect(screen.getByText('-2,36')).toBeTruthy() // -14,66 − (−12,30)
  expect(screen.getByText('▼ erro diminuiu')).toBeTruthy()
  expect(screen.getByText(/diminuiu o erro médio em 2,08 kcal\/mol/)).toBeTruthy()
  expect(screen.getByRole('button', { name: 'Baixar CSV' })).toBeTruthy()
})

test('CSV do relatório usa ponto decimal e aspas quando preciso', () => {
  const csv = reportCsv([{ ...done, request: { ...request, name: 'Ácido, 9,12' } }])
  const [header, row] = csv.trim().split('\n')
  expect(header.split(',')).toContain('previsto_menos_exp')
  expect(row).toBe('"Ácido, 9,12",Cc1ccoc1,finished,6,-14.660,fila,2.080,-12.580,-12.640,-12.300,atct,-0.280,-2.360,0.060,-2.080,melhorou')
})

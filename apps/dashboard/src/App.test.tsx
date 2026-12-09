import { cleanup, fireEvent, render, screen, within } from '@testing-library/react'
import type { ReactNode } from 'react'
import { afterEach, beforeEach, expect, test, vi } from 'vitest'
import { App } from './App'

vi.mock('recharts', () => {
  const container = ({ children }: { children?: ReactNode }) => <div>{children}</div>
  const empty = () => null
  return {
    Area: empty, AreaChart: container, Bar: empty, BarChart: container, CartesianGrid: empty, Cell: empty,
    ComposedChart: container, LabelList: empty, Legend: empty, Line: empty, Pie: container, PieChart: container,
    ReferenceLine: empty, ResponsiveContainer: container, Scatter: empty, ScatterChart: container,
    Tooltip: empty, XAxis: empty, YAxis: empty,
  }
})

const progress = {
  queue: { total: 4, ok: 2, pending: 1, rerun: 0, running: 0, reserved: 0, skipped: 1 },
  semi_imperium: { path: '/data/store', exists: true, molecules: 1, runs: 2,
    calculations: 3, states: { pending: 1, running: 0, reserved: 0, verified: 0, unverified: 0, saddle: 0, failed: 2 } },
}
const summary = { path: '/data/exp.csv', rows: 4,
  by_source: { atct: 2, 'nist:gas': 2 }, by_source_family: { atct: 2, nist: 2 },
  flags: { conflict_flag: 1, validation_only: 1, low_priority_only: 0, stewart_reference: 0 },
  uncertainty_kind: { reported: 3, none: 1 } }
const comparison = { path: '/data/vs_cbs.csv', units: 'kcal/mol; cbs_minus_exp = H298_cbs - H298_exp',
  stats: { n: 2, mae: 2, bias: 2, rmse: 2.24 }, points: [
    { exp_id: 'exp_1', mol_id: 'cbs_1', smiles: 'C', nheavy: 1, source: 'atct', H298_exp: -17, H298_cbs: -16, cbs_minus_exp: 1, uncertainty: .1, conflict_flag: false, low_priority_only: false, validation_only: false },
    { exp_id: 'exp_2', mol_id: 'cbs_2', smiles: 'CCO', nheavy: 3, source: 'nist:gas', H298_exp: -56, H298_cbs: -53, cbs_minus_exp: 3, uncertainty: null, conflict_flag: true, low_priority_only: false, validation_only: true },
  ] }

function histogram(column: string, label: string, n: number) {
  return { column, label, unit: 'kcal/mol', n, below: 0, above: 0, mean: -5, median: -5, p05: -10, p95: 0,
    minimum: -10, maximum: 0, bins: [{ start: -10, end: -5, count: Math.ceil(n / 2) }, { start: -5, end: 0, count: Math.floor(n / 2) }] }
}

function profile(key: string, rows: number, extra: Record<string, unknown> = {}) {
  return { key, title: key, path: `/data/${key}.csv`, rows, unique_smiles: rows, nheavy: { 1: 1, 3: rows - 1 },
    composition: { CH: 1, CHO: rows - 1, CHN: 0, CHNO: 0 }, categories: {}, histograms: [], by_nheavy: [],
    pairs: [], pairs_total: 0, missing_columns: [], manifest: null, ...extra }
}

const expProfile = profile('exp', 4, { histograms: [histogram('H298_exp', 'Entalpia', 4)] })
const cbsProfile = profile('cbs', 10, {
  categories: { multiplicity: { 1: 9, 2: 1 }, charge: { 0: 10 }, smiles_count: { 1: 8, 2: 2 } },
  histograms: [histogram('H298_cbs', 'Entalpia CBS', 10), histogram('cbs_b3', 'Correção', 10)],
  manifest: { source_citation: 'Dobbelaere et al. 2024' },
})
const rows = (key: string) => ({ key, columns: ['mol_id', 'smiles', 'H298_cbs'], total: 2, matched: 2, offset: 0, limit: 25,
  rows: [{ mol_id: `${key}_row_1`, smiles: 'C', H298_cbs: -17.8 }, { mol_id: `${key}_row_2`, smiles: 'CCO', H298_cbs: -56.2 }] })

const trainingStatus = {
  progress: { total: 27335, ok: 10, pending: 27000, rerun: 3, running: 1, skipped: 21 },
  job: { state: 'idle', pid: null, started_at: null, heartbeat_at: null, finished_at: null, workers: 0, limit: null, done: 0, failed: 0, message: '', stop_requested: false },
  geometries: 10,
  failures: [],
  activity: { in_flight: [], recent: [], mean_elapsed_s: null },
  cpu_count: 16,
}

function json(data: unknown, status = 200): Response {
  return new Response(JSON.stringify(data), { status, headers: { 'Content-Type': 'application/json' } })
}

function mockApi(overrides: Record<string, () => Response> = {}) {
  const routes: Record<string, () => Response> = {
    '/api/health': () => json({ status: 'ok', can_dispatch: true }),
    '/api/dataset/progress': () => json(progress),
    '/api/experimental/summary': () => json(summary),
    '/api/experimental/comparison': () => json(comparison),
    '/api/tables/exp/profile': () => json(expProfile),
    '/api/tables/cbs/profile': () => json(cbsProfile),
    '/api/training/status': () => json(trainingStatus),
    ...overrides,
  }
  const fetchMock = vi.fn((input: RequestInfo | URL) => {
    const path = String(input)
    const table = path.match(/^\/api\/tables\/(\w+)\/rows/)
    if (table) return Promise.resolve(json(rows(table[1])))
    const route = routes[path]
    return route ? Promise.resolve(route()) : Promise.resolve(json({ detail: 'not mocked' }, 404))
  })
  vi.stubGlobal('fetch', fetchMock)
  return fetchMock
}

function openTab(name: RegExp) {
  const menu = within(screen.getByRole('navigation', { name: 'Telas' }))
  const top = menu.queryByRole('button', { name })
  if (top) { fireEvent.click(top); return }
  if (!screen.queryByRole('navigation', { name: 'Submenu de Dados' })) fireEvent.click(menu.getByRole('button', { name: /Dados/ }))
  fireEvent.click(within(screen.getByRole('navigation', { name: 'Submenu de Dados' })).getByRole('button', { name }))
}

/** O app abre no hub Delta Chemistry; as telas de dados vivem no módulo Delta Entalpia. */
function renderDeltaEnthalpy() {
  const view = render(<App />)
  fireEvent.click(within(screen.getByRole('navigation', { name: 'Módulos de propriedade' })).getByRole('button', { name: /Delta Entalpia/ }))
  return view
}

beforeEach(() => { window.localStorage.clear() })
afterEach(() => { cleanup(); vi.unstubAllGlobals() })

test('resumo escreve o estado do projeto com números reais', async () => {
  mockApi()
  renderDeltaEnthalpy()
  expect(await screen.findByText('API ativa')).toBeInTheDocument()
  const text = screen.getByRole('region', { name: 'Resumo em texto' })
  await within(text).findByText('10')
  expect(text).toHaveTextContent(/reúne 10 geometrias/)
  expect(text).toHaveTextContent(/tem 4 moléculas medidas/)
  expect(text).toHaveTextContent(/das quais 2 também têm valor CBS/)
  expect(text).toHaveTextContent(/concluiu 2 de 4 moléculas da fila \(50%\)/)
  expect(screen.queryByText(/legado/i)).not.toBeInTheDocument()
  expect(screen.queryByText('PM7 concluído')).not.toBeInTheDocument()
  expect(screen.queryByText('PM7 (legado)')).not.toBeInTheDocument()
  const queue = screen.getByRole('region', { name: 'Fila do treinamento' })
  expect(within(queue).getByRole('img', { name: /Estados da fila/ })).toHaveAccessibleName(/Na fila \(pending\): 1/)
  const store = screen.getByRole('region', { name: 'Semi-Imperium' })
  expect(within(store).getByRole('img', { name: /Estado mais recente/ })).toHaveAccessibleName(/Falhou: 2/)
})

test('informa quando a API está indisponível e permite reconectar', async () => {
  let calls = 0
  const fetchMock = mockApi({ '/api/health': () => (calls++ === 0 ? json({ detail: 'unavailable' }, 503) : json({ status: 'ok', can_dispatch: true })) })
  render(<App />)
  expect(await screen.findByText('API indisponível')).toBeInTheDocument()
  fireEvent.click(screen.getByRole('button', { name: 'Reconectar' }))
  expect(await screen.findByText('API ativa')).toBeInTheDocument()
  expect(fetchMock.mock.calls.filter(([path]) => path === '/api/health')).toHaveLength(2)
})

test('mostra estados vazios da fila e do store', async () => {
  mockApi({ '/api/dataset/progress': () => json({
    queue: { total: 0, ok: 0, pending: 0, rerun: 0, running: 0, reserved: 0, skipped: 0 },
    semi_imperium: { ...progress.semi_imperium, exists: false, calculations: 0, states: {} },
  }) })
  renderDeltaEnthalpy()
  expect(await screen.findByText('A fila está vazia.')).toBeInTheDocument()
  expect(screen.getByText(/Store ainda não existe/)).toBeInTheDocument()
})

test('aba experimental filtra validação, conflito e busca ID', async () => {
  const fetchMock = mockApi()
  renderDeltaEnthalpy()
  openTab(/Experimental/)
  // Primeiro carregamento do chunk lazy (gráficos) passa de 1 s no jsdom quando nenhum teste anterior o aqueceu.
  expect(await screen.findByText('Paridade CBS × experimental', {}, { timeout: 5000 })).toBeInTheDocument()
  expect(screen.getByText('Erro por tamanho da molécula')).toBeInTheDocument()
  expect(screen.getByText('O que é a tabela experimental?')).toBeInTheDocument()
  expect(screen.getByRole('img', { name: /Moléculas por família de fonte/ })).toHaveAccessibleName(/atct: 2; nist: 2/)
  expect(screen.getByRole('row', { name: /exp_2 cbs_2/ })).toHaveTextContent('só validação, conflito')
  fireEvent.click(screen.getByLabelText('Só validação'))
  const stats = screen.getByLabelText('Estatísticas dos pares filtrados')
  expect(within(stats).getByText('Pares no recorte').parentElement?.parentElement).toHaveTextContent('1')
  expect(screen.queryByRole('row', { name: /exp_1 cbs_1/ })).not.toBeInTheDocument()
  fireEvent.change(screen.getByLabelText('Buscar ID, SMILES ou fonte'), { target: { value: 'cbs_1' } })
  expect(screen.getByText('Nenhum par corresponde aos filtros.')).toBeInTheDocument()
  expect(await screen.findByRole('region', { name: 'Valores experimentais' })).toBeInTheDocument()
  expect(fetchMock).toHaveBeenCalledWith('/api/experimental/comparison', expect.any(Object))
})

test('aba experimental mantém contagens se a comparação falha', async () => {
  mockApi({ '/api/experimental/comparison': () => json({ detail: 'file not found', path: '/data/vs_cbs.csv' }, 503) })
  renderDeltaEnthalpy()
  openTab(/Experimental/)
  expect(await screen.findByText('4', { selector: '.metric' })).toBeInTheDocument()
  const alerts = await screen.findAllByRole('alert')
  expect(alerts.some((alert) => alert.textContent?.includes('/data/vs_cbs.csv'))).toBe(true)
})

test('aba CBS explica a tabela e permite ordenar a tabela completa', async () => {
  const fetchMock = mockApi()
  renderDeltaEnthalpy()
  openTab(/CBS/)
  expect(await screen.findByText('O que é a tabela CBS?')).toBeInTheDocument()
  expect(await screen.findByText('Dobbelaere et al. 2024')).toBeInTheDocument()
  expect(await screen.findByText('cbs_row_1')).toBeInTheDocument()
  fireEvent.click(screen.getByRole('button', { name: /ΔHf CBS/ }))
  await screen.findByText('cbs_row_1')
  expect(fetchMock.mock.calls.some(([path]) => String(path).includes('/api/tables/cbs/rows') && String(path).includes('sort=H298_cbs'))).toBe(true)
})

test('aba CBS explica quando o CSV não está no computador', async () => {
  mockApi({ '/api/tables/cbs/profile': () => json({ detail: 'file not found', path: '/data/cbs_referencia.csv' }, 503) })
  renderDeltaEnthalpy()
  openTab(/CBS/)
  expect(await screen.findByRole('region', { name: 'Arquivo não encontrado' })).toHaveTextContent('data/cbs_referencia.csv')
})

test('abre no hub Delta Chemistry: Resumos e Sobre, sem as abas do módulo', async () => {
  mockApi()
  render(<App />)
  const menu = within(screen.getByRole('navigation', { name: 'Telas' }))
  expect(menu.getAllByRole('button').map((button) => button.textContent)).toEqual(['Resumos', 'Sobre'])
  expect(menu.getByRole('button', { name: 'Resumos' })).toHaveAttribute('aria-current', 'page')
  expect(await screen.findByText('Nenhum resultado ainda')).toBeInTheDocument()
  expect(menu.queryByRole('button', { name: /Dados|Calcular PM7|Treinar modelo|Prever ΔH/ })).not.toBeInTheDocument()
  fireEvent.click(menu.getByRole('button', { name: 'Sobre' }))
  expect(await screen.findByText('Rapidez com precisão, em três passos')).toBeInTheDocument()
  expect(screen.getByText(/Hoje só existe o módulo de entalpia de formação/)).toBeInTheDocument()
})

test('barra lateral: hub Delta Chemistry e módulo Delta Entalpia, que traz as telas de dados', async () => {
  mockApi()
  render(<App />)
  const sidebar = screen.getByRole('complementary', { name: 'Navegação lateral' })
  const hub = within(within(sidebar).getByRole('navigation', { name: 'Hub' })).getByRole('button', { name: /Delta Chemistry/ })
  expect(hub).toHaveAttribute('aria-current', 'true')
  const module = within(within(sidebar).getByRole('navigation', { name: 'Módulos de propriedade' })).getByRole('button', { name: /Delta Entalpia/ })
  expect(module).toHaveTextContent('Entalpia de formação (estado padrão)')
  expect(module).not.toHaveAttribute('aria-current')
  expect(within(sidebar).getAllByRole('button')).toHaveLength(2)
  fireEvent.click(module)
  expect(module).toHaveAttribute('aria-current', 'true')
  expect(hub).not.toHaveAttribute('aria-current')
  expect(screen.getByLabelText('Local atual')).toHaveTextContent('Delta Chemistry/Delta Entalpia')
  openTab(/CBS/)
  expect(await screen.findByText('O que é a tabela CBS?')).toBeInTheDocument()
  fireEvent.click(module)
  expect(within(screen.getByRole('navigation', { name: 'Submenu de Dados' })).getByRole('button', { name: 'CBS' })).toHaveAttribute('aria-current', 'page')
  fireEvent.click(hub)
  expect(within(screen.getByRole('navigation', { name: 'Telas' })).getAllByRole('button').map((button) => button.textContent)).toEqual(['Resumos', 'Sobre'])
})

test('módulo Delta Entalpia: Resumo, Calcular PM7, Treinar modelo, Prever ΔH e Dados', async () => {
  mockApi()
  renderDeltaEnthalpy()
  const menu = within(screen.getByRole('navigation', { name: 'Telas' }))
  expect(menu.getAllByRole('button').map((button) => button.textContent?.replace('▾', ''))).toEqual(['Resumo', 'Calcular PM7', 'Treinar modelo', 'Prever ΔH', 'Dados'])
  expect(screen.queryByRole('navigation', { name: 'Submenu de Dados' })).not.toBeInTheDocument()
  fireEvent.click(menu.getByRole('button', { name: /Dados/ }))
  const sub = within(screen.getByRole('navigation', { name: 'Submenu de Dados' }))
  expect(sub.getAllByRole('button').map((button) => button.textContent)).toEqual(['Experimental', 'CBS'])
  expect(await screen.findByText('Paridade CBS × experimental')).toBeInTheDocument()
  fireEvent.click(sub.getByRole('button', { name: 'CBS' }))
  expect(await screen.findByText('O que é a tabela CBS?')).toBeInTheDocument()
  expect(menu.getByRole('button', { name: /Dados/ })).toHaveAttribute('aria-current', 'page')
  fireEvent.click(menu.getByRole('button', { name: 'Treinar modelo' }))
  expect(await screen.findByText('Cinco etapas, sem vazamento de dados')).toBeInTheDocument()
  expect(screen.queryByRole('navigation', { name: 'Submenu de Dados' })).not.toBeInTheDocument()
  fireEvent.click(menu.getByRole('button', { name: 'Prever ΔH' }))
  expect(await screen.findByText('Preveja uma molécula')).toBeInTheDocument()
  fireEvent.click(menu.getByRole('button', { name: 'Calcular PM7' }))
  expect(await screen.findByRole('img', { name: /Andamento do treinamento/ })).toBeInTheDocument()
})

test('cabeçalho só tem a marca; o botão do menu lateral fica abaixo dele', () => {
  mockApi()
  render(<App />)
  const header = screen.getByRole('banner')
  expect(within(header).getByText('Delta Chemistry')).toBeInTheDocument()
  const toggle = screen.getByRole('button', { name: 'Ocultar menu lateral' })
  expect(header).not.toContainElement(toggle)
  expect(header.compareDocumentPosition(toggle) & Node.DOCUMENT_POSITION_FOLLOWING).toBeTruthy()
})

test('menu lateral pode ser ocultado e a escolha é lembrada', () => {
  mockApi()
  const { unmount } = render(<App />)
  expect(screen.getByRole('button', { name: 'Ocultar menu lateral' })).toHaveAttribute('aria-expanded', 'true')
  fireEvent.click(screen.getByRole('button', { name: 'Ocultar menu lateral' }))
  expect(screen.queryByRole('complementary', { name: 'Navegação lateral' })).not.toBeInTheDocument()
  expect(screen.getByRole('button', { name: 'Mostrar menu lateral' })).toHaveAttribute('aria-expanded', 'false')
  expect(window.localStorage.getItem('grimperium.sidebar.open')).toBe('false')
  unmount()
  render(<App />)
  expect(screen.queryByRole('complementary', { name: 'Navegação lateral' })).not.toBeInTheDocument()
  fireEvent.click(screen.getByRole('button', { name: 'Mostrar menu lateral' }))
  expect(screen.getByRole('complementary', { name: 'Navegação lateral' })).toBeInTheDocument()
})

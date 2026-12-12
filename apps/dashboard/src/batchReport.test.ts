import { expect, test } from 'vitest'
import { expComparisons, expSummary } from './batchReport'
import type { ReportRow } from './batchReport'

const row = (name: string, pm7: number | null, predicted: number | null, exp: number | null): ReportRow => ({
  name, smiles: name, state: 'finished', nheavy: 1, pm7, source: 'fila', delta: null, predicted, cbs: null, exp, expSource: '',
})

test('compara PM7 e previsto contra o EXP e conta quem melhorou', () => {
  const comparisons = expComparisons([
    row('melhora', -10, -12, -12.5), // |2,5| → |0,5|
    row('piora', -20, -17, -19), // |1| → |2|
    row('igual', -5, -3, -4), // |1| → |1|
    row('sem exp', -1, -2, null),
    row('sem previsto', -1, null, -1),
  ])
  expect(comparisons.map((c) => [c.row.name, c.outcome])).toEqual([['melhora', 'melhorou'], ['piora', 'piorou'], ['igual', 'igual']])
  expect(comparisons[0].change).toBeCloseTo(-2)

  const summary = expSummary(comparisons)!
  expect(summary.n).toBe(3)
  expect(summary.pm7.mae).toBeCloseTo(1.5) // (2,5 + 1 + 1) / 3
  expect(summary.predicted.mae).toBeCloseTo(3.5 / 3)
  expect(summary.pm7.bias).toBeCloseTo((2.5 - 1 - 1) / 3)
  expect(summary.predicted.rmse).toBeCloseTo(Math.sqrt((0.25 + 4 + 1) / 3))
  expect(summary.predicted.maxAbs).toBeCloseTo(2)
  expect(summary.pm7.sumAbs).toBeCloseTo(4.5)
  expect([summary.improved, summary.worsened, summary.same]).toEqual([1, 1, 1])
  expect(summary.gained).toBeCloseTo(2)
  expect(summary.lost).toBeCloseTo(1)
})

test('sem nenhuma molécula com EXP não há resumo', () => {
  expect(expSummary(expComparisons([row('a', -1, -2, null)]))).toBeNull()
})

# Prever ΔH de uma molécula (protocolo 2)

Decisões do usuário (2026-12-09): uma molécula pelo nome; molécula nova roda o
protocolo 2 na central, em processo destacado; usuário escolhe rodada + modelo.

Fluxo: nome/SMILES → PubChem (ou SMILES direto) → identidade canônica →
reaproveita PM7 + geometria da fila (status ok, mesma assinatura, mínimo
confirmado) ou roda `run_task` numa pasta própria da previsão → 1SCF para os
descritores MOPAC → RDKit → `pipeline.transform` → `learner.predict`.

Recusa: modelo cuja `protocol_signature` difere da assinatura canônica local.
Avisos: molécula no treino do modelo (previsão dentro da amostra), tamanho fora
da faixa de átomos pesados do treino.

## Itens

- [x] `descriptors.py`: extrair `single_point_descriptors` público (usado pelo treino e pela previsão)
- [x] `ml/prediction_run.py`: registro (`predictions/`), busca na fila, cálculo, previsão; `python -m`
- [x] `webapi/predictions.py` + rotas: resolver nome, iniciar, listar, ler, cancelar (killpg)
- [x] Testes Python: previsão reaproveitando a fila, recusa por assinatura, API
- [x] Painel: `PredictView.tsx` no lugar do placeholder + `api.ts` + teste vitest
- [x] CHANGELOG + docs do painel
- [x] Gates: black, ruff, mypy --strict, pytest (ml, webapi), vitest, tsc
- [x] Prova real: prever uma molécula já calculada da fila com um modelo treinado

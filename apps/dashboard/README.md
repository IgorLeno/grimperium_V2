# Dashboard local

`index.html` é a entrada do Vite. Abrir esse arquivo com `file://` não executa o
aplicativo: o navegador não transforma os módulos TypeScript/React nem resolve
o caminho `/src/main.tsx`.

Para ver dados reais, inicie a API a partir da raiz do repositório:

```bash
poetry run uvicorn grimperium.webapi.app:create_app --factory --host 127.0.0.1 --port 8000
```

Confira `http://127.0.0.1:8000/api/health` (deve retornar `status: ok`). Em
outro terminal, inicie o frontend:

```bash
cd apps/dashboard
npm run dev
```

Abra o endereço HTTP mostrado pelo Vite (normalmente
`http://localhost:5173/`). O Vite encaminha `/api` para a porta 8000. Se a API
ou um CSV estiver indisponível, a tela mostra o erro e oferece recarga.

Em um aplicativo com suporte a preview de servidores, `.claude/launch.json`
define as duas configurações: inicie `grimperium-api` e depois
`grimperium-dashboard`. As portas são fixas porque o proxy do Vite aponta para
`127.0.0.1:8000`.

## Delta Chemistry, hub e módulos

O dashboard é o shell do **Delta Chemistry**: um hub de rotinas de cálculo de
propriedades com métodos rápidos corrigidos por machine learning (Δ-learning)
a partir de dados de métodos mais precisos. A **barra lateral** tem dois grupos:

| Item | O que é |
|------|---------|
| **Delta Chemistry** (hub, tela principal) | Resumos e Sobre — nada específico de uma propriedade |
| **Delta Entalpia** (módulo) | Entalpia de formação no estado padrão (PM7 corrigido com CBS): Resumo, Dados, Treinamento, Delta Learning e Cálculo |

O menu superior mostra só as abas do item ativo: as telas do Delta Entalpia
existem apenas dentro do módulo. O botão **Menu**, que oculta/mostra a barra
lateral, fica numa barra abaixo do cabeçalho; o cabeçalho guarda só a marca e o
menu superior.

As rotinas são construídas e mantidas no back-end Python e rodam também pela
linha de comando. O painel **só aciona e acompanha**; não monta rotinas.

Para adicionar um módulo, crie o componente de telas (modelo:
`src/DeltaEnthalpyModule.tsx`) e inclua uma entrada em `MODULES`
(`src/modules.ts`) com nome, propriedade e abas. O hub é `HUB` no mesmo
arquivo (componente `src/DeltaModule.tsx`).

## Telas do hub Delta Chemistry

| Menu | O que mostra |
|------|--------------|
| **Resumos** | Compilado dos resultados obtidos pelas rotinas. Ainda não há resultados consolidados: a tela mostra o estado vazio e aponta para o Treinamento. |
| **Sobre** (última) | Explica o hub: a ideia do Δ-learning em três passos, como o hub se organiza, módulos disponíveis, escopo atual e glossário. |

## Telas do módulo Delta Entalpia

Menu superior com submenu (definido em `src/modules.ts`):

| Menu | Submenu | O que mostra | Fonte |
|------|---------|--------------|-------|
| **Resumo** | — | Resumo em texto com números ao vivo, pipeline em 5 passos, mapa das duas tabelas, fila do treinamento (Semi-Imperium contra o total da fila), store Semi-Imperium, ideia do Δ-learning e glossário. | `/api/dataset/progress`, perfis das tabelas, comparação |
| **Dados** | **Experimental** | O que é a tabela; distribuições; comparação CBS × experimental (concordância, paridade, erro por tamanho e fonte); tabela completa pesquisável. | `data/experimental.csv`, `data/experimental_vs_cbs.csv` |
| | **CBS** | O que é a referência CBS; entalpia, tamanho, elementos, correção CBS − B3LYP, spin/carga, SMILES repetidos; tabela completa. | `data/cbs_referencia.csv` |
| **Treinamento** | — | Rotina Semi-Imperium (protocolo 2): barra de andamento contra o total da fila (uma molécula por SMILES do CBS), iniciar/parar com moléculas em paralelo e limite, falhas recentes com o motivo. Atualiza a cada 5 s. | `/api/training/status`, `/api/training/start`, `/api/training/stop` |
| **Treinar modelo** | — | Seleção de KRR, XGBoost e Conjunto (com pesos), treino em processo separado, histórico comparado ao PM7 puro, portão de qualidade, paridade, erro por tamanho e maiores erros. | `/api/model/*` |
| **Prever ΔH** | — | Nome (PubChem) ou SMILES → PM7 da fila (protocolo 2, mesma assinatura) ou protocolo 2 rodado na central → descritores 1SCF → rodada e modelo escolhidos. Uma previsão por vez, cancelável; avisa molécula do treino e tamanho fora da faixa. | `/api/predict/*` |

Cada gráfico traz um bloco **“Como ler”** em linguagem simples. Os CSVs
ficam fora do Git; sem eles, a aba correspondente explica onde copiar o
arquivo. Tema claro/escuro segue o sistema operacional.

## Treinamento (Delta Entalpia)

O painel aciona e acompanha a rotina; o cálculo roda no back-end e também pelo terminal:

```bash
poetry run python -m semi_imperium.training status
poetry run python -m semi_imperium.training run --workers 3 --limit 10
poetry run python -m semi_imperium.training stop
```

A fila nasce de `data/cbs_referencia.csv` (somente leitura; `--csv` aponta outro
arquivo): uma molécula por SMILES, a do conformer de referência (menor
`conformer_rank_by_h298`, que é o de menor H298), 27.335 moléculas. Ela é
semeada na primeira execução em `data/semi_imperium/training.sqlite3`, que
guarda o estado de cada molécula (`pending`, `running`, `ok`, `rerun`, `skip`),
as tentativas e o resultado; reexecutar continua de onde parou. Cada molécula
aceita grava `data/semi_imperium/geometrias/<mol_id>/` com o `.xyz`, o `.out` da
otimização, o `.freq.out` da verificação e um `.json`. A API inicia a rotina
como subprocesso do mesmo comando (`run`). `GRIMPERIUM_ROOT` aponta a API para
outra pasta no formato do repositório (usado para ensaiar em uma cópia dos dados).

## API

| Rota | Conteúdo |
|------|----------|
| `GET /api/health` | Saúde da API e se ela pode acionar a rotina (`can_dispatch`) |
| `GET /api/dataset/progress` | Andamento da fila de treinamento (contra o total da fila) e store Semi-Imperium |
| `GET /api/experimental/summary` · `/comparison` | Fontes/flags e pares CBS × experimental |
| `GET /api/tables/{exp,cbs}/profile` | Distribuições: tamanho, composição CHON, histogramas (99% central; extremos contados à parte), categorias, erro por tamanho e nuvem de paridade (até 4.000 pontos) |
| `GET /api/tables/{exp,cbs}/rows?q=&offset=&limit=&sort=&desc=` | Linhas paginadas (máx. 200) com busca e ordenação |
| `GET /api/training/status` | Andamento da fila (SQLite), estado do job, geometrias guardadas e falhas recentes |
| `POST /api/training/start` · `/stop` | Inicia (`workers` 1–8, `limit` opcional) ou pede parada; só origens locais; 409 se já há job vivo |
| `GET /api/model/overview` · `/api/model/runs/{id}` | Dados disponíveis, rodadas e pontos de teste de uma rodada |
| `POST /api/model/runs` · `/api/model/runs/{id}/cancel` | Inicia ou cancela um treino de modelo; só origens locais; 409 se já há treino vivo ou faltam moléculas |

As rotas de escrita são só as de treinamento, modelo e células; `tests/webapi/test_app.py` garante isso.

## Verificação

```bash
cd apps/dashboard
npm run lint && npm run typecheck && npm run test && npm run build
cd ../.. && poetry run pytest tests/webapi -q
```

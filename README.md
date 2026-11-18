# Quantum Causality Lab — Scientific Core

**Versão:** `0.1.0a1` — **Sprint 1 (núcleo de canais), implementação inicial testada localmente**.
**Contrato científico:** `QCL-MATH-001/v0.2.1`.
**Estado:** Sprint 0 ainda possui P0 pendentes; não há SDP QC-CC nem conclusão de QCS-01.

O Quantum Causality Lab investiga recursos necessários para simular processos quânticos com controle da ordem causal. Nesta versão, o escopo é um núcleo de canais executável e verificável; não é uma implementação de QC-CC geral nem uma prova sobre tempo ou causalidade fundamental.

## Estrutura

| Módulo | Contrato implementado |
|---|---|
| `src/qclab/channels.py` | Choi não normalizada (`input⊗output`), Kraus, CPTP, link product, quantum switch, fixture adaptativa limitada |
| `src/qclab/representations.py` | PTM na ordem `(I,X,Y,Z)`, esfera de Bloch, canais não unitais, rotação eixo–ângulo, coordenadas hermitianas |
| `src/qclab/tensors.py` | Operadores com rótulos/dimensões físicas, permutações e traço parcial sem inferência silenciosa |
| `src/qclab/superchannels.py` | Supercanal serial de um slot e switch de canal desconhecido com segundo canal **conhecido** por dilatação de Stinespring controlada |
| `src/qclab/distances.py` | Referência analítica de distância diamante e backend numérico **opcional e não certificado** |
| `src/qclab/exact.py` | Campo exato `Q(sqrt(5))`, grupo icosaédrico e 60 rotações |
| `src/qclab/certificates.py` | Menores modulares não nulos; posto 35 certificado com limite superior teórico |
| `src/qclab/validation.py` | Fixture didática de Farkas; **não** verifica certificados QC-CC |
| `scripts/run_sprint0.py` | Auditoria matemática do protótipo icosaédrico |
| `scripts/run_sprint1.py` | Fixture determinística PTM/Bloch e caso de Stinespring conhecido |
| `docs/specs-v0.2.1/` | Documentos normativos científicos, de engenharia e visualização |
| `evidence/` | Resultados reproduzíveis e hashes de origem; diferenciar evidência de prova |

## Execução local

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[dev]'
python -m pytest
python scripts/run_sprint0.py
python scripts/run_sprint1.py
python scripts/estimate_sdp_memory.py
```

Apenas para uma **estimativa numérica** de norma diamante, não para certificação matemática:

```bash
python -m pip install -e '.[sdp]'
```

Esta fase **não exige GitHub Actions**. A execução local é a referência operacional enquanto não houver minutos disponíveis.

## Evidências e escopo

- [Sprint 1 — status e limites](docs/SPRINT-1-STATUS.md)
- [Sprint 0 — pendências P0 preservadas](docs/SPRINT-0-STATUS.md)
- [API e convenções científicas](docs/SPRINT-1-API.md)
- [Audit Sprint 1](evidence/sprint1-audit.json)
- [Fixture de Bloch para futura visualização V2](evidence/bloch-scene-fixture.json)
- [Certificado de coprimalidade modular](evidence/sprint0-denominator-check.json)
- [Referência acadêmica e GPL](docs/BASELINE-AND-LICENSE.md)

**Distinção importante:** a simulação do switch quando uma caixa-preta é **conhecida** permite controlar sua dilatação. Isso **não** resolve o problema QCS-01 de duas caixas-pretas desconhecidas. Nenhum SDP universal QC-CC foi executado ou declarado como certificado.

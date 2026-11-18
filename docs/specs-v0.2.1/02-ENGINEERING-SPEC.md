# Quantum Causality Lab — Engineering Specification

**ID:** QCL-ENG-001  
**Versão:** 0.2.1 — design de sistema, não implementação  
**Data:** 18/11/2026  
**Dependências:** [01-SCIENTIFIC-SPEC.md](01-SCIENTIFIC-SPEC.md), [MATHEMATICAL-CONVENTIONS.md](MATHEMATICAL-CONVENTIONS.md), [04-SPRINT-0-CHECKLIST.md](04-SPRINT-0-CHECKLIST.md)

## 1. Decisões arquiteturais

**Princípio:** cálculo e validação em um núcleo determinístico e testável; visualização é consumidora de resultados, nunca fonte de evidência científica.

Arquitetura proposta: monorepo com pacotes Python para álgebra quântica e otimização, API assíncrona para experimentos e interface web TypeScript com React/Three.js (React Three Fiber). As bibliotecas e versões concretas deverão ser fixadas em lockfiles durante o primeiro ciclo de implementação, após teste de compatibilidade.

**Não iniciar com:** execução de SDPs grandes no browser; otimização distribuída; integração com hardware quântico real; demonstrações físicas não verificadas; dependência direta de código GPL no núcleo proprietário sem exame prévio da licença.

### Diagrama lógico

```mermaid
flowchart TD
  W[Web UI e cenas 3D] --> A[API de experimentos]
  A --> J[Fila de jobs e estado]
  J --> M[Núcleo matemático]
  J --> S[Solver SDP]
  M --> P[Fixtures e provas algébricas]
  S --> V[Verificador independente]
  P --> R[Artefatos imutáveis de resultado]
  V --> R
  R --> A
  A --> W
```

## 2. Estrutura proposta

```text
quantum-causality-lab/
  README.md
  docs/
    scientific/
    engineering/
    visualization/
    references/
    MATHEMATICAL-CONVENTIONS.md      # contrato matemático de referência
    04-SPRINT-0-CHECKLIST.md         # portões de Sprint 0
    05-QC-CC-FORMULATION.md          # modelagem por histórico e lacunas bloqueantes
  packages/
    quantum-core/              # Python: canais, Choi, switch, composição
    group-algebra/             # Python: SO(3), A5, Q(sqrt(5)), bases
    optimization/              # Python: FO / MIX / QC-CC / solvers
    verification/              # Python: checagem primal/dual independente
    schemas/                   # Contratos JSON, tipos e versionamento
  apps/
    api/                       # REST, jobs, streaming de progresso
    web/                       # React/TypeScript/React Three Fiber
  fixtures/
    analytical/
    channel-families/
    icosahedral/
    sdp-baselines/
  experiments/
    qcs-01/
  artifacts/
    manifests/
    solutions/
    certificates/
  tests/
    unit/
    integration/
    properties/
    regression/
```

A árvore é uma proposta. Nenhuma pasta precisa ser criada antes de congelar os contratos matemáticos.

## 3. Núcleo matemático (M0)

### 3.1 Interfaces conceituais

```python
# Assinaturas de referência, não implementação:
class HilbertSpace: ...
class LabeledTensor: ...       # eixo físico explicitamente rotulado
class QuantumChannel: ...     # CPTP + metadados do canal
class ChoiOperator: ...       # convenção, ordem de tensores, normalização
class QuantumSwitch: ...
class QuantumComb: ...
class CausalStrategy: ...     # tipo: FO, MIX ou QC_CC
```

Exigir que transformações de tensores retenham índices de entrada/saída e validem compatibilidade de dimensões. **Nunca** permitir manipulação silenciosa de matrizes `np.ndarray` sem metadados quando envolvem `link product`, troca de ordem ou traço parcial.

### 3.2 Funções matemáticas obrigatórias

- `channel_to_choi`, `choi_to_channel`, `is_cptp`, `compose_channels`
- `partial_trace`, `permute_labeled_axes`, `link_product`, `superchannel_apply` — API do *link product* exige mapa de portas ligadas e convenção `QCL-MATH-001/v0.2.1`
- `switch_kraus`, `switch_choi`, `switch_apply`
- `depolarizing_channel`, `unitary_channel`, `noisy_unitary_channel`
- `diamond_distance_half` para instâncias pequenas, com relatório das condições solver
- `pauli_transfer_matrix`, `bloch_action`
- `matrix_to_hermitian_coordinates` com convenção determinística

### 3.3 Invariantes

1. Choi hermitiana positiva para qualquer canal gerado.
2. Traço parcial sobre a saída igual à identidade.
3. Evolução de estado independente da representação de Kraus escolhida.
4. Invariância por fase global de \(U\) e de \(V\).
5. Para amostras, `switch_choi` coincide com resultados de aplicação direta de Kraus, inclusive em referência emaranhada.
6. Trocar as etiquetas A e B e o estado de controle produz as relações de simetria esperadas, verificadas com a mesma convenção.
7. Para slots independentes `A1,A2,B1,B2`, ligação é multilinear em cada entrada; após identificar canais repetidos, a dependência pode ser quadrática. Testar ambas as condições, também nos históricos QC-CC.
8. Composição via índices reproduz a composição direta de Kraus e a expressão do *link product*; comparar contra o `linkFAST.m` somente no escopo estado→canal para o qual ele é documentado.

## 4. Grupo icosaédrico e base exata (M1)

### 4.1 Tipos

- `ExactQuadratic`: número exato \(a+b\sqrt5\), com \(a,b\in\mathbb Q\) e operações canônicas.
- `ExactAlgebraicComplex`: extensão \(\mathbb Q(\sqrt5,i)\) quando a matriz de Choi computacional exigir coeficientes imaginários; priorizar prova de posto na representação real de Pauli.
- `ExactRotation3`: matriz 3×3 sobre \(\mathbb Q(\sqrt5)\), validando \(R^\mathsf T R=I\), \(\det R=1\).
- `GroupElement`: identificador estável, matriz, ordem, classe de conjugação opcional.
- `BasisCertificate`: lista ordenada de 35 elementos, colunas-pivô, documento de eliminação, prova de posto e hashes dos dados.

### 4.2 Algoritmo e validação

**Gerar:** a partir de vértices do icosaedro, obter todas as isometrias próprias que preservem o conjunto, sem tolerâncias flutuantes. Alternativa: gerar pelo fechamento de geradores exatos de ordem 2, 3 ou 5, com verificação de ordem e cardinalidade.

**Verificar:** cardinalidade 60, identidade, inversos, fechamento sob multiplicação, determinante 1, preservação dos 12 vértices.

**Converter:** Choi em base de Pauli por operador linear fixo; manter todos os coeficientes em \(\mathbb Q(\sqrt5)\) para \(\eta=1/2\).

**Extrair base:** ordenar elementos canonicamente, formar colunas `vec(J_eta,R ⊗ J_eta,R)` e realizar pivoteamento exato sem heurísticas probabilísticas. A seleção deve ser reprodutível em máquinas diferentes.

**Provar:** posto dos 60 = 35 e posto dos 35 selecionados = 35; validar relações com a decomposição 1+9+25.

**Separar:** `exact_basis` (prova e reconstrução simbólica) de `numeric_basis` (base escalonada, condicionamento e otimização).

### 4.3 Condicionamento

Medir `condition_number` para \(\eta\in\{0,0.25,0.5,0.75,0.9,0.99\}\). Comparar base bruta, normalização por setores \(\ell\) e versões com SVD em alta precisão. Condicionamento não afeta posto matemático exato; afeta resultados numéricos e tolerâncias de SDP.

**Fallback definido:** (i) reescalonar coordenadas por setor \(\ell\), (ii) trocar base por outra com menor condicionamento, (iii) usar precisão elevada/intervalar, (iv) em aproximação, calcular/limitar \(\kappa_\eta\kappa_\lambda\). Seleção baseada em erro final e resíduos, **não** em limiar universal fixo de número de condição. Uma base de coeficientes de Wigner ortogonal no espaço de funções pode continuar exigindo reescalamento ao ser convertida em Choi.

## 5. Motor de otimização (M2)

### 5.1 Formatos das estratégias

- `FO(strategy_order)`: uma sequência de A1/A2/B1/B2, com circuitos comb e traços parciais apropriados. Os dois slots A são **acessos ao mesmo canal A**; os dois B, ao mesmo canal B. A multilinearidade é testada antes da identificação.
- `MIX`: combinação convexa subnormalizada de estratégias FO; considerar seis ordens não equivalentes por rótulos A/B. Pesos podem depender dos níveis de ruído conhecidos \(\eta,\lambda\), nunca das unitárias desconhecidas \(U,V\).
- `QC_CC`: históricos clássicos de consultas e variáveis PSD conforme Wechs et al. (2021). A formulação completa deverá ser transcrita na documentação matemática, incluindo sistemas externos e condições de normalização por histórico.

**Atenção:** um comb válido de quatro slots deve preservar explicitamente controle + alvo na interface externa; restringir ou descartar o controle altera o problema.

### 5.2 Modo de viabilidade

Entrada: família, \(\eta,\lambda\), limites \(q_A,q_B\), classe, conjunto finito de teste, representação, tolerância e solver. Saída: resultado primal/dual, resíduos, diagnóstico numérico, consumo de recursos e metadados.

- Primeiro modo: FO ordem ABAB, orçamento (2,2), \(\eta=\lambda=1/2\).
- Segundo modo: seis ordens FO.
- Terceiro: MIX.
- Quarto: QC-CC.

**Só progredir** para uma classe mais geral quando os modelos menores tiverem passado testes básicos de consistência. Não é obrigatório provar inviabilidade numa classe menor para testar a maior; a sequência é uma estratégia de validação e custo.

### 5.3 Ferramentas candidatas

- NumPy, SciPy, SymPy para álgebra e validação.
- CVXPY para protótipos de otimização; **Clarabel, SCS e MOSEK** como candidatos, conforme capacidade PSD, licenciamento, precisão e tamanho. A escolha final exige benchmarks reproduzíveis (não presumir que Clarabel seja mais rápido em todos os SDPs).
- Qiskit opcional como **oráculo de referência** para circuitos pequenos, não como dependência obrigatória do núcleo.
- Biblioteca independente (ou módulo isolado) para verificação com aritmética de intervalos/precisão arbitrária.

O repositório `mtcq/switch_simulation` contém MATLAB/YALMIP/solvers e arquivos de base. Deve ser usado primeiro para estudar convenções e reproduzir números publicados. **Não copiar código GPL-3.0** para o novo projeto sem decisão explícita sobre compatibilidade de licença e distribuição.

### 5.4 Status de solver versus status de evidência

```text
SolverStatus: OPTIMAL | INFEASIBLE | APPROXIMATE | UNKNOWN | TIMEOUT | ERROR
Evidence:     ANALYTIC_PROOF | VERIFIED_CERTIFICATE | UNVERIFIED_NUMERIC | UNKNOWN
Scope:        FO_ORDER | ALL_FO | MIX | QC_CC
```

`solver_status=INFEASIBLE` não implica `evidence=VERIFIED_CERTIFICATE`. Um certificado deve guardar restrições originais, dual, margem verificada, PSD e limites de erro.

**Equações QC-CC:** o contrato completo dos históricos, normalizações e respectivas matrizes de dimensão variável deverá ser desenvolvido em [05-QC-CC-FORMULATION.md](05-QC-CC-FORMULATION.md) durante a Sprint 0, incluindo correspondência formal à Proposição 5 de Wechs et al. (2021). Não programar o SDP QC-CC até fechar esse documento e suas fixtures.

**Contrato dual:** serializar o sistema \(\mathcal A(X)=b, X\in K\), os multiplicadores \(y\), a checagem de \(\mathcal A^*(y)\in K^*\) e a margem estritamente negativa \(\langle b,y\rangle\) com arredondamento certificado. O cone PSD de uma matriz isolada não substitui o cone dual do SDP completo. As classes FO/MIX/QC-CC devem ter validadores separados. Ver [MATHEMATICAL-CONVENTIONS.md](MATHEMATICAL-CONVENTIONS.md#6-hierarquia-de-estratégias-primal-e-dual).

## 6. Contratos de dados e proveniência (M3)

### 6.1 Manifesto de experimento

```json
{
  "schema_version": "0.2.1",
  "experiment_id": "qcs-01-sample",
  "problem": "QCS-01",
  "eta": "1/2",
  "lambda": "1/2",
  "query_budget": {"A": 2, "B": 2},
  "strategy_class": "FO",
  "order": ["A1", "B1", "A2", "B2"],
  "channel_family": "depolarized_unknown_unitary_qubit",
  "test_set": "icosahedral_basis_35x35_v1",
  "basis_selection": {
    "selection_sha256": null,
    "rotations_60_sha256": null,
    "ordered_indices": null,
    "encoding": "canonical-json-utf8",
    "selection_artifact": "basis-selection.json"
  },
  "choi_convention": "input_output_unnormalized_v1",
  "conventions_id": "QCL-MATH-001/v0.2.1",
  "link_product": "partial_transpose_on_connected_output_v1",
  "slot_identification": {"A1": "A", "A2": "A", "B1": "B", "B2": "B"},
  "output_axes": ["C.in", "T.in", "C.out", "T.out"],
  "solver": {"name": "TBD", "version": "TBD"},
  "evidence": "UNKNOWN",
  "provenance": {"git_commit": "TBD", "input_hash": "TBD"}
}
```

Os campos `TBD` e `null` fazem parte da especificação, não são resultados de execução. **Execuções científicas em estado final devem rejeitar `selection_sha256=null`**: a lista de índices, a ordem de enumeração e o hash de conteúdo devem ser fixados antes de avaliar o SDP. O nome `icosahedral_basis_35x35_v1` por si só não identifica uma base reproduzível.

### 6.2 Artefatos imutáveis

- Manifesto JSON com hash SHA-256;
- Matrizes em formato binário versionado e documentação de eixos (reais e imaginários ou formato complexo interoperável);
- Dados algébricos exatos com frações e radicais serializados sem arredondamento;
- Solução primal e dual com identificação de cone e restrições;
- Relatório de verificação independente;
- Metadados de ambiente, bibliotecas, tolerância e consumo de RAM/CPU;
- Relatório legível por pessoa (`.md`/`.html`).

Nenhum artefato deve ser rotulado como prova apenas pelo nome do arquivo.

## 7. API de pesquisa e jobs

Proposta mínima de endpoints:

```text
GET  /v1/health
GET  /v1/models
GET  /v1/reference-cases
GET  /v1/bases/icosahedral?eta=1/2
POST /v1/experiments
GET  /v1/experiments/{id}
GET  /v1/experiments/{id}/artifacts
GET  /v1/experiments/{id}/events      # SSE/streaming opcional
POST /v1/verify/{artifact_id}
```

`POST /v1/experiments` cria job com confirmação do servidor e registra parâmetros antes do cálculo. Não há execução de código arbitrário do usuário na primeira versão. Limitar tamanho de inputs, filas, memória e concorrência para evitar exaustão por SDPs grandes.

A UI exibirá resultados matemáticos concluídos ou parciais **com rótulo de evidência**. Um job em execução pode fornecer progresso técnico, mas não pode atualizar uma afirmação científica para “provada”.

## 8. Testes, CI e aceitação

### 8.1 Camadas de testes

- **Unitários:** álgebras matriciais, aritmética \(\mathbb Q(\sqrt5)\), normalização de Choi, transposição parcial, permutações.
- **Property-based:** CPTP, invariância por fase global, fechamento do grupo, independência de representação de Kraus.
- **Comparativos:** aplicação de canal em densidades aleatórias versus reconstrução via Choi, switch via Kraus versus Choi; `link_product` via contração de índices comparado com composição direta.
- **Multilinearidade:** FO/MIX/QC-CC com quatro slots independentes e combinações lineares por slot; **não** exigir linearidade em J_A após identificar A1=A2.
- **Padding:** consulta adicional com preparação/descartes não altera mapa externo quando o canal CPTP é usado apenas no recurso descartável.
- **Exatos:** grupo 60, posto 35, soma de setores 1+9+25, casos-limite.
- **SDP fixtures:** casos viáveis e inviáveis matematicamente conhecidos, incluindo versões menores com dual verificável.
- **Integração:** API/jobs/artefatos e UI mostrando mesmo resultado.
- **Regressão:** convenções matemáticas imutáveis durante uma versão major da especificação.

### 8.2 Definition of Done de cada etapa

| Marco | Entrega | Bloqueio para avanço |
|---|---|---|
| M0 | Operações quânticas verificadas | Falha de CPTP, Choi ou controle coerente |
| M1 | Grupo 60 + base 35 exatos | Posto não verificado em aritmética exata |
| M2 | FO ABAB com fixtures | Dados apenas de solver sem referência |
| M3 | Pipeline de certificado independente | Certificado não passível de verificação |
| M4 | MIX e QC-CC com restrições publicadas | Confusão de classes ou slots repetidos |
| M5 | UI vinculada ao motor matemático | Visualização não corresponde aos resultados |

## 9. Desempenho e política de execução

- M0/M1 devem ser possíveis offline em workstation comum, sem GPU dedicada obrigatória.
- M2/M4 terão benchmarks reais antes de prometer execução em tempo real. Em caso de custo elevado: jobs assíncronos e visualização de resultados pré-calculados.

### 9.1 Dimensões de referência e plano de capacidade

O tamanho de um **Hilbert** não é o número de entradas de uma **matriz** PSD. Para quatro slots de canais de qubit:

| Representação densa hipotética | Fatores qubit | Dim. Hilbert | Matriz de processo | Entradas complexas | Apenas matriz `complex128` |
|---|---:|---:|---:|---:|---:|
| Apenas portas dos 4 slots | 8 | 256 | 256×256 | 65.536 | ≈1 MiB |
| 4 slots + controle/target externos in/out | 12 | 4.096 | 4.096×4.096 | 16.777.216 | ≈256 MiB |

A segunda linha é um **limite de referência de representação densa**, não uma previsão do número efetivo de variáveis de cada bloco FO/MIX/QC-CC. Canonicalização, múltiplos blocos, cones reais equivalentes e fatorizações de solver podem elevar substancialmente RAM/tempo. Sem compressão/simetria, essa representação pode não caber confortavelmente numa workstation.

Os prefixos de tipos de consultas de comprimento 0,1,2,3,4 válidos no orçamento (2,2) somam 1+2+4+6+6=19. Isso **não** determina o número de blocos PSD por histórico: o formalismo de instrumentos e a normalização por ramo precisam ser enumerados separadamente.

**Portão de capacidade:** antes de FO 4 slots/QC-CC, exportar por classe: `hilbert_factors`, `psd_block_shapes`, `n_psd_blocks`, `n_real_scalar_variables`, `n_equalities`, `estimated_canonicalization_ram`, `expected_solver_ram` e valores medidos em fixture reduzida. Não escolher MOSEK/SCS/Clarabel nem prometer tempo de execução antes desse inventário.
- Diferenciar tarefa exata algébrica de SDP numérico. Não truncar silenciosamente cálculos exatos para `float64`.
- Otimizar por simetria e base somente após equivalência matemática validada.
- Capturar memória pico, número de variáveis, cone PSD, tempo de solver e qualidade dos resíduos.

## 10. Segurança, licenças e integridade

- Sem execução de código arbitrário recebido pela API; circuitos definidos por DSL controlada ou bibliotecas de fixtures.
- Jobs isolados e com limites de RAM/CPU/duração; autenticação antes de publicar o laboratório.
- Proteger certificados contra substituição; ligar artefatos à versão do código e das definições.
- Referenciar repositórios e artigos com versões/commits. Avaliar GPL-3.0 antes de reutilizar partes do repositório de Bavaresco/Quintino; leitura metodológica e testes independentes não exigem copiar suas fontes.
- Marcar preprints não revisados como fontes preliminares.

## 11. Roadmap técnico

**Sprint 0 — Fechamento das convenções, protótipo icosaédrico e capacidade:** gerar as **60 rotações exatas** de \(A_5\) e verificar **posto 35 em representação algébrica** antes de aprovar o fallback de condicionamento (S0-P0-08). A Sprint 0 **não** precisa finalizar a seleção ótima de 35 colunas ou o certificado serializado para produção. Validar `MATHEMATICAL-CONVENTIONS.md`, composição por índices e `linkFAST.m` no seu escopo, testes multilineares de quatro slots, inventário dimensional FO/MIX/QC-CC, condicionamento da base, cones duais de fixtures e licença; usar [checklist de aceite](04-SPRINT-0-CHECKLIST.md).  
**Sprint 1 — Núcleo de canais:** Choi/Kraus/PTM/quantum switch, testes.  
**Sprint 2 — Álgebra exata:** consolidar o protótipo \(A_5\) da Sprint 0; selecionar determinística e exatamente 35 das 60 rotações, gerar `basis-selection.json`, verificar `selection_sha256`, comparar condicionamento da base bruta versus base setorial, certificar os coeficientes de reconstrução e preparar o JSON final de prova de posto.  
**Sprint 3 — Casos de controle:** casos unitários/conhecidos, verificações cruzadas.  
**Sprint 4 — FO SDP:** ABAB, seis ordens, dados e certificados.  
**Sprint 5 — MIX e QC-CC:** formulações por histórico e benchmarks.  
**Sprint 6 — UI e exploração 3D:** integrar cenas V2/V3 aos artefatos já validados; V2 pode ter protótipo **após Sprint 1**, V3 depende do encerramento da **Sprint 2**. A entrega conjunta V2+V3 é posterior à Sprint 2.  
**Sprint 7 — Relatório científico:** reprodutibilidade, limites e resultado QCS-01 (inclusive inconclusivo).

O número de sprints não implica duração ou promessa de execução em segundo plano. As estimativas serão estabelecidas apenas depois de medir os primeiros protótipos.

## 12. Questões a decidir no início da Sprint 0

1. Fixar versões das bibliotecas após teste de compatibilidade.
2. Confirmar/medir dimensões dos blocos PSD das estratégias de quatro slots com controle/alvo, separando Hilbert de número de entradas.
3. **Validar** a indexação e os nomes já formalmente definidos para o *link product* frente ao baseline; nenhuma alteração silenciosa da convenção.
4. Definir o verificador de intervalos e protocolo de exportação primal/dual.
5. Selecionar se o deployment será local, remoto ou híbrido. A especificação matemática não deve depender dessa escolha.

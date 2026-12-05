/* Графический интерфейс xrdtoolkit: очередь drag-and-drop, запуск, результаты. */
'use strict';

const $ = (id) => document.getElementById(id);
let state = null;
let pollTimer = null;
let currentSample = null;

const MODE_LABELS = {
  peaks: 'Найти пики',
  identify: 'Найти фазы по базе',
  refine: 'Уточнить заданные фазы',
};

// ---------------------------------------------------------------- утилиты ---

function log(message) {
  const box = $('log');
  const stamp = new Date().toLocaleTimeString('ru-RU');
  box.textContent += `[${stamp}] ${message}\n`;
  box.scrollTop = box.scrollHeight;
}

function fmt(value, digits = 2) {
  if (value === null || value === undefined || value === '') return '—';
  const num = Number(value);
  if (!Number.isFinite(num)) return '—';
  return num.toLocaleString('ru-RU', {
    minimumFractionDigits: digits, maximumFractionDigits: digits,
  });
}

function fmtSize(bytes) {
  if (!bytes && bytes !== 0) return '—';
  if (bytes < 1024) return `${bytes} Б`;
  if (bytes < 1024 * 1024) return `${(bytes / 1024).toFixed(1)} КБ`;
  return `${(bytes / 1024 / 1024).toFixed(1)} МБ`;
}

async function postJSON(url, payload) {
  const response = await fetch(url, {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify(payload || {}),
  });
  return response.json();
}

async function getJSON(url) {
  const response = await fetch(url);
  return response.json();
}

function showModal(title, text) {
  $('modalTitle').textContent = title;
  $('modalText').textContent = text || '';
  $('modal').hidden = false;
}

// ---------------------------------------------------------- работа с API ---

function pathOf(file) {
  if (file.path) return file.path;
  if (file.webkitRelativePath) return file.webkitRelativePath;
  return '';
}

async function uploadFile(itemId, file) {
  const response = await fetch('/api/upload', {
    method: 'POST',
    headers: {
      'X-File-Name': encodeURIComponent(file.name),
      'X-Item-Id': itemId,
    },
    body: file,
  });
  return response.json();
}

async function registerFiles(fileList) {
  const files = Array.from(fileList || []);
  if (!files.length) return;
  log(`Добавлено файлов в очередь: ${files.length}`);
  const sourceFolder = ($('sourceFolder') || {}).value || '';
  for (const file of files) {
    const source = pathOf(file);
    let result = await postJSON('/api/add', {
      items: [{ name: file.name, path: source || null }],
      source_folder: sourceFolder.trim(),
    });
    const added = (result.items || [])[0];
    if (added && added.needs_upload) {
      log(`Файл ${file.name}: сервер не видит путь, передаём содержимое.`);
      result = await uploadFile(added.id, file);
    }
    if (result && result.state) applyState(result.state);
  }
  await refresh();
}

async function refresh() {
  const data = await getJSON('/api/state');
  applyState(data);
  return data;
}

function applyState(data) {
  if (!data) return;
  state = data;
  renderQueue();
  renderProgress();
  renderConfigList();
  $('dbStatus').textContent = data.database_exists
    ? `база эталонов: ${data.database}`
    : `база эталонов не найдена: ${data.database}`;
  $('dbStatus').classList.toggle('pill-warn', !data.database_exists);
  $('workDir').textContent = `каталог результатов: ${data.work_dir}`;
  if (data.params) fillParams(data.params);
  if (data.effective) fillAdvanced(data.effective);
}

let advancedDirty = false;

function fillAdvanced(effective) {
  if (advancedDirty) return;
  const refine = effective.refine || {};
  const analyze = effective.analyze || {};
  if (refine.method) $('refineMethod').value = refine.method;
  if (refine.width && refine.width.model) $('widthModel').value = refine.width.model;
  if (refine.max_iterations) $('maxIterations').value = refine.max_iterations;
  if (refine.input) $('refineInput').value = refine.input;
  if (refine.plot_smoothing_points) {
    $('plotSmoothing').value = refine.plot_smoothing_points;
  }
  if (analyze.min_score !== undefined && analyze.min_score !== null) {
    $('minScore').value = analyze.min_score;
  }
}

function fillParams(params) {
  const setIfEmpty = (id, value) => {
    const node = $(id);
    if (node && document.activeElement !== node) node.value = value;
  };
  setIfEmpty('twoThetaMin', params.two_theta_min);
  setIfEmpty('twoThetaMax', params.two_theta_max);
  setIfEmpty('wavelength', params.wavelength);
  setIfEmpty('wavelengthSource', params.wavelength_source);
  setIfEmpty('backgroundMethod', params.background_method);
  setIfEmpty('peakThresholdMode', params.peak_threshold_mode);
  setIfEmpty('peakThresholdValue', params.peak_threshold_value);
  setIfEmpty('phaseModelPath', params.phase_model_path);
  setIfEmpty('databasePath', params.database_path);
  const mode = document.querySelector(`input[name="mode"][value="${params.mode}"]`);
  if (mode && document.activeElement !== mode) mode.checked = true;
}

// ------------------------------------------------------------- очередь ---

function renderQueue() {
  const body = $('queueBody');
  const items = (state && state.items) || [];
  body.innerHTML = '';
  const nameCounts = {};
  items.forEach((item) => { nameCounts[item.name] = (nameCounts[item.name] || 0) + 1; });

  items.forEach((item, index) => {
    const row = document.createElement('tr');
    row.className = `row-${item.status}`;
    row.dataset.id = item.id;

    const idx = document.createElement('td');
    idx.className = 'col-idx';
    idx.textContent = String(index + 1);
    row.appendChild(idx);

    const fileCell = document.createElement('td');
    const name = document.createElement('div');
    name.className = 'file-name';
    name.textContent = item.name;
    if (nameCounts[item.name] > 1) {
      const dup = document.createElement('span');
      dup.className = 'dup-badge';
      dup.textContent = 'одинаковое имя';
      dup.title = 'Файлы с одинаковым именем различаются отпечатком и путём';
      name.appendChild(dup);
    }
    const pathLine = document.createElement('div');
    pathLine.className = 'file-path';
    if (item.source_path) {
      const parts = String(item.source_path).split(/[\\/]/).filter(Boolean);
      const dir = parts.length > 1 ? parts[parts.length - 2] : '';
      pathLine.textContent = dir
        ? `…/${dir}/${parts[parts.length - 1]}`
        : String(item.source_path);
    } else {
      pathLine.textContent = 'путь не передан браузером — файл скопирован в каталог сессии';
    }
    pathLine.classList.add('distinct');
    if (item.fingerprint) {
      const print = document.createElement('span');
      print.className = 'fingerprint';
      print.textContent = `отпечаток ${item.fingerprint}`;
      pathLine.appendChild(print);
    }
    fileCell.appendChild(name);
    fileCell.appendChild(pathLine);
    row.appendChild(fileCell);

    const size = document.createElement('td');
    size.className = 'col-size';
    size.textContent = fmtSize(item.size);
    row.appendChild(size);

    const statusCell = document.createElement('td');
    statusCell.className = 'col-status';
    const badge = document.createElement('span');
    badge.className = `badge badge-${item.status}`;
    badge.textContent = statusLabel(item);
    statusCell.appendChild(badge);
    const message = document.createElement('div');
    message.className = 'status-msg';
    message.textContent = item.message || '';
    statusCell.appendChild(message);
    (item.stages || []).forEach((stage) => {
      const line = document.createElement('div');
      line.className = `stage stage-${stage.status}`;
      line.textContent = `${stage.name}${stage.message ? ': ' + stage.message : ''}`;
      statusCell.appendChild(line);
    });
    row.appendChild(statusCell);

    const act = document.createElement('td');
    act.className = 'col-act';
    const remove = document.createElement('button');
    remove.className = 'btn ghost small';
    remove.textContent = 'Убрать';
    remove.title = 'Убрать файл из очереди';
    remove.onclick = async () => {
      await postJSON('/api/remove', { id: item.id });
      await refresh();
    };
    act.appendChild(remove);
    row.appendChild(act);

    row.ondblclick = () => openSample(item.id);
    row.title = 'Двойной щелчок — открыть результат обработки';
    body.appendChild(row);
  });

  $('queueEmpty').hidden = items.length > 0;
  const ready = items.filter((i) => i.status === 'ready').length;
  $('processBtn').textContent = `Обработать ${ready} ${pluralFiles(ready)}`;
  $('processBtn').disabled = ready === 0 || (state && state.busy);
  $('retryBtn').disabled = !(state && state.failed > 0) || (state && state.busy);
  $('clearQueue').disabled = items.length === 0;
}

function pluralFiles(count) {
  const n = Math.abs(count) % 100;
  const last = n % 10;
  if (n > 10 && n < 20) return 'файлов';
  if (last === 1) return 'файл';
  if (last >= 2 && last <= 4) return 'файла';
  return 'файлов';
}

function statusLabel(item) {
  switch (item.status) {
    case 'ready': return 'готов';
    case 'queued': return 'в очереди';
    case 'running': return 'обработка';
    case 'done': return 'готов';
    case 'failed': return 'ошибка';
    case 'error': return 'ошибка';
    default: return item.status;
  }
}

function renderProgress() {
  if (!state) return;
  $('progress').textContent = state.progress_text || 'Готово 0 из 0';
  if (state.failed) {
    $('progress').textContent += `, ошибок: ${state.failed}`;
    $('progress').classList.add('has-error');
  } else {
    $('progress').classList.remove('has-error');
  }
}

function renderConfigList() {
  const select = $('configList');
  const configs = (state && state.configs) || [];
  const current = select.value;
  select.innerHTML = '';
  configs.forEach((cfg) => {
    const option = document.createElement('option');
    option.value = cfg.name;
    option.textContent = cfg.name;
    select.appendChild(option);
  });
  if (current && configs.some((c) => c.name === current)) select.value = current;
}

// ------------------------------------------------------------ параметры ---

function collectParams() {
  const advancedRaw = $('advancedJson').value.trim();
  let advanced = {};
  let error = null;
  if (advancedRaw) {
    try { advanced = JSON.parse(advancedRaw); } catch (e) { error = String(e); }
  }
  const extra = {
    refine: { method: $('refineMethod').value },
  };
  if ($('widthModel').value) {
    extra.refine.width = { model: $('widthModel').value };
    if ($('widthModel').value === 'constant_fwhm') {
      extra.refine.width.size_refine = false;
      extra.refine.width.strain_refine = false;
    }
  }
  if ($('maxIterations').value) {
    extra.refine.max_iterations = Number($('maxIterations').value);
  }
  const analyze = { min_score: Number($('minScore').value || 60) };
  if ($('refineInput').value) {
    extra.refine.input = $('refineInput').value;
  }
  if ($('plotSmoothing').value) {
    extra.refine.plot_smoothing_points = Number($('plotSmoothing').value);
  }
  const params = {
    mode: (document.querySelector('input[name="mode"]:checked') || {}).value || 'identify',
    two_theta_min: Number($('twoThetaMin').value),
    two_theta_max: Number($('twoThetaMax').value),
    wavelength: Number($('wavelength').value),
    wavelength_source: $('wavelengthSource').value,
    background_method: $('backgroundMethod').value,
    peak_threshold_mode: $('peakThresholdMode').value,
    peak_threshold_value: Number($('peakThresholdValue').value),
    phase_model_path: $('phaseModelPath').value.trim(),
    database_path: $('databasePath').value.trim(),
    advanced: Object.assign({}, advanced, extra),
  };
  if (error) $('advancedHint').textContent = `Ошибка JSON: ${error}`;
  else $('advancedHint').textContent = '';
  return params;
}

let paramsTimer = null;
function pushParams() {
  clearTimeout(paramsTimer);
  paramsTimer = setTimeout(async () => {
    const result = await postJSON('/api/params', collectParams());
    if (result && result.state) applyState(result.state);
  }, 250);
}

// -------------------------------------------------------------- результат ---

async function openSample(itemId) {
  const data = await getJSON(`/api/sample?id=${encodeURIComponent(itemId)}`);
  if (!data.ok) {
    showModal('Результат недоступен', data.error || 'неизвестная ошибка');
    return;
  }
  currentSample = data.sample;
  const panel = $('resultPanel');
  panel.hidden = false;
  $('resultSample').textContent = `${currentSample.name} (${currentSample.sample_id || '—'})`;
  $('resultNote').textContent = currentSample.message || '';

  const report = currentSample.report || {};
  renderMetrics(report.metrics || []);
  renderConvergence(report.convergence);
  renderPhases(report.phases || []);
  renderPlots(report.plots || [], report.difference_curve);
  renderFiles(report.files || []);
  panel.scrollIntoView({ behavior: 'smooth', block: 'start' });
  log(`Открыт результат: ${currentSample.name}`);
}

function renderMetrics(metrics) {
  const box = $('metrics');
  box.innerHTML = '';
  if (!metrics.length) {
    box.innerHTML = '<p class="hint">Показатели недоступны: уточнение не выполнялось.</p>';
    return;
  }
  metrics.forEach((metric) => {
    const card = document.createElement('div');
    card.className = 'metric';
    const title = document.createElement('div');
    title.className = 'metric-title';
    title.textContent = metric.title;
    const value = document.createElement('div');
    value.className = 'metric-value';
    if (metric.value === null || metric.value === undefined) {
      value.textContent = '—';
      value.classList.add('metric-missing');
    } else {
      value.textContent = metric.percent
        ? `${fmt(metric.value * 100, 2)} %`
        : fmt(metric.value, 3);
    }
    card.appendChild(title);
    card.appendChild(value);
    if (metric.reason) {
      const reason = document.createElement('div');
      reason.className = 'metric-reason';
      reason.textContent = 'недоступно';
      card.appendChild(reason);
    }
    card.onclick = () => showModal(
      metric.title,
      `${metric.hint}\n\n${metric.reason ? `Причина недоступности: ${metric.reason}` : ''}`
        + `\n\nN = ${metric.n_observations}, P = ${metric.n_independent_parameters}`
    );
    box.appendChild(card);
  });
}

function renderConvergence(info) {
  const box = $('convergence');
  box.innerHTML = '';
  if (!info) {
    box.innerHTML = '<p class="hint">Журнал уточнения недоступен: уточнение не выполнялось.</p>';
    return;
  }
  const rows = [
    ['Метод', info.method],
    ['Вход уточнения', info.input ? info.input.column : '—'],
    ['Итераций', info.n_iterations],
    ['Причина остановки', info.stop_reason || info.message],
    ['Целевая функция χ²', info.objective_chi2 === null || info.objective_chi2 === undefined
      ? '—' : fmt(info.objective_chi2, 3)],
    ['Сходимость', info.converged ? 'достигнута' : `не достигнута (${info.status || '—'})`],
    ['Схема весов', info.weights_scheme],
    ['N точек / P параметров', `${info.n_observations} / ${info.n_independent_parameters}`],
  ];
  if (info.input && info.input.noise_gain && info.input.noise_gain !== 1) {
    rows.push(['Подавление шума сглаживанием',
      `×${fmt(info.input.noise_gain, 3)} (неопределённости пересчитаны)`]);
  }
  const table = document.createElement('table');
  table.className = 'kv';
  rows.forEach(([key, value]) => {
    const tr = document.createElement('tr');
    const th = document.createElement('th');
    th.textContent = key;
    const td = document.createElement('td');
    td.textContent = value === null || value === undefined ? '—' : String(value);
    tr.appendChild(th); tr.appendChild(td);
    table.appendChild(tr);
  });
  box.appendChild(table);
}

function renderPhases(phases) {
  const table = $('phasesTable');
  table.innerHTML = '';
  if (!phases.length) {
    table.innerHTML = '<tbody><tr><td class="hint">Состав фаз неизвестен: phases.csv не найден или ни одна фаза не прошла порог score.</td></tr></tbody>';
    return;
  }
  const head = document.createElement('thead');
  const headRow = document.createElement('tr');
  ['Фаза', 'Название', 'Доля, %', 'score', 'a, Å', 'Объём, Å³', 'Размер, нм', 'ε, Δd/d']
    .forEach((title) => {
      const th = document.createElement('th');
      th.textContent = title;
      headRow.appendChild(th);
    });
  head.appendChild(headRow);
  table.appendChild(head);
  const body = document.createElement('tbody');
  phases.forEach((phase) => {
    const tr = document.createElement('tr');
    const cells = [
      phase.phase_id, phase.name,
      phase.w_percent === '' || phase.w_percent === undefined ? '—' : fmt(phase.w_percent, 2),
      fmt(phase.score, 1),
      phase.a ? fmt(phase.a, 4) : '—',
      phase.volume_A3 ? fmt(phase.volume_A3, 1) : '—',
      phase.size_nm ? fmt(phase.size_nm, 2) : '—',
      phase.strain ? Number(phase.strain).toExponential(2).replace('e', '·10^') : '—',
    ];
    cells.forEach((value) => {
      const td = document.createElement('td');
      td.textContent = value === null || value === undefined ? '—' : String(value);
      tr.appendChild(td);
    });
    body.appendChild(tr);
  });
  table.appendChild(body);
}

function renderPlots(plots, differenceCurve) {
  const box = $('plots');
  box.innerHTML = '';
  if (!plots.length) {
    box.innerHTML = '<p class="hint">Графики недоступны: обработка с графиками не выполнялась.</p>';
    return;
  }
  plots.forEach((plot) => {
    const wrap = document.createElement('figure');
    const img = document.createElement('img');
    img.src = `/api/file?path=${encodeURIComponent(plot.path)}`;
    img.alt = plot.title;
    img.loading = 'lazy';
    const caption = document.createElement('figcaption');
    caption.textContent = plot.title;
    wrap.appendChild(img);
    wrap.appendChild(caption);
    box.appendChild(wrap);
  });
  if (!differenceCurve) {
    const note = document.createElement('p');
    note.className = 'hint';
    note.textContent = 'Разностная кривая недоступна: нужен результат уточнения (fit.csv).';
    box.appendChild(note);
  }
}

function renderFiles(files) {
  if (!files.length) return;
  const box = $('plots');
  const list = document.createElement('div');
  list.className = 'filelist';
  files.forEach((file) => {
    const link = document.createElement('a');
    link.href = `/api/file?path=${encodeURIComponent(file.path)}`;
    link.target = '_blank';
    link.textContent = file.title;
    list.appendChild(link);
  });
  box.appendChild(list);
}

// ---------------------------------------------------------------- запуск ---

async function startProcessing() {
  const params = collectParams();
  const result = await postJSON('/api/start', {
    mode: params.mode,
    phase_model: params.phase_model_path,
  });
  if (!result.ok) {
    showModal('Обработка не запущена', result.error || 'неизвестная ошибка');
    return;
  }
  log(`Запущена обработка ${result.queued} файл(ов), режим «${MODE_LABELS[result.mode] || result.mode}»`);
  if (result.state) applyState(result.state);
}

async function retryFailed() {
  const result = await postJSON('/api/retry', {});
  if (!result.ok) {
    showModal('Повтор не выполнен', result.error || 'неизвестная ошибка');
    return;
  }
  log(`Повтор: в обработку отправлено ${result.queued} файл(ов)`);
  if (result.state) applyState(result.state);
}

async function saveConfig() {
  const name = $('configName').value.trim() || 'config';
  const result = await postJSON('/api/config/save', { name });
  $('configHint').textContent = result.ok
    ? `сохранено: ${result.path}`
    : `не удалось сохранить: ${result.error || ''}`;
  if (result.state) applyState(result.state);
}

async function loadConfig() {
  const name = $('configList').value;
  if (!name) {
    $('configHint').textContent = 'выберите конфигурацию из списка';
    return;
  }
  const result = await postJSON('/api/config/load', { name });
  if (!result.ok) {
    $('configHint').textContent = `не удалось загрузить: ${result.error || ''}`;
    return;
  }
  $('configHint').textContent = `загружена конфигурация «${name}»`;
  $('advancedJson').value = '';
  advancedDirty = false;
  await refresh();
}

// ---------------------------------------------------------- обработчики ---

function initDropzone() {
  const zone = $('dropzone');
  ['dragenter', 'dragover'].forEach((name) => {
    zone.addEventListener(name, (event) => {
      event.preventDefault();
      event.stopPropagation();
      zone.classList.add('dragover');
    });
  });
  ['dragleave', 'drop'].forEach((name) => {
    zone.addEventListener(name, (event) => {
      event.preventDefault();
      event.stopPropagation();
      if (name === 'dragleave' && zone.contains(event.relatedTarget)) return;
      zone.classList.remove('dragover');
    });
  });
  zone.addEventListener('drop', (event) => {
    event.preventDefault();
    event.stopPropagation();
    registerFiles(event.dataTransfer.files);
  });

  // перетаскивание в любое место окна
  ['dragover', 'drop'].forEach((name) => {
    document.addEventListener(name, (event) => {
      event.preventDefault();
      if (name === 'drop' && event.dataTransfer && event.dataTransfer.files.length) {
        registerFiles(event.dataTransfer.files);
      }
    });
  });
}

function initControls() {
  $('pickFiles').onclick = () => $('fileInput').click();
  $('fileInput').onchange = (event) => {
    registerFiles(event.target.files);
    event.target.value = '';
  };
  $('loadDemo').onclick = async () => {
    const result = await postJSON('/api/load-demo', {});
    const added = (result.items || []).length;
    log(added ? `Добавлено демо-данных: ${added} файл(ов)` : 'Демо-данные не найдены в поставке');
    if (result.state) applyState(result.state);
  };
  $('clearQueue').onclick = async () => {
    await postJSON('/api/clear', {});
    await refresh();
  };
  $('processBtn').onclick = startProcessing;
  $('retryBtn').onclick = retryFailed;
  $('saveConfig').onclick = saveConfig;
  $('loadConfig').onclick = loadConfig;
  $('closeResult').onclick = () => { $('resultPanel').hidden = true; };
  $('modalClose').onclick = () => { $('modal').hidden = true; };
  $('modal').onclick = (event) => { if (event.target === $('modal')) $('modal').hidden = true; };
  $('openFolder').onclick = async () => {
    if (!currentSample) return;
    const result = await postJSON('/api/open', { id: currentSample.id });
    if (!result.ok) {
      showModal('Папка не открыта', `${result.error || ''}\n\n${result.path || ''}`);
    } else {
      log(`Папка результатов: ${result.path}`);
    }
  };

  document.querySelectorAll('input[name="mode"]').forEach((radio) => {
    radio.onchange = pushParams;
  });
  ['refineMethod', 'widthModel', 'maxIterations', 'minScore', 'advancedJson',
    'refineInput', 'plotSmoothing']
    .forEach((id) => {
      const node = $(id);
      if (!node) return;
      const handler = () => { advancedDirty = true; pushParams(); };
      node.oninput = handler;
      node.onchange = handler;
    });
  ['twoThetaMin', 'twoThetaMax', 'wavelength', 'wavelengthSource', 'backgroundMethod',
    'peakThresholdMode', 'peakThresholdValue', 'phaseModelPath', 'databasePath']
    .forEach((id) => {
      const node = $(id);
      if (!node) return;
      node.oninput = pushParams;
      node.onchange = pushParams;
    });
}

function init() {
  initDropzone();
  initControls();
  refresh().then((data) => {
    log('Интерфейс готов. Перетащите файлы дифрактограмм в окно.');
    if (data && data.database_exists) {
      log(`База эталонов: ${data.database}`);
    } else {
      log('ВНИМАНИЕ: база эталонов не найдена — режим «Найти фазы по базе» не сработает.');
    }
  });
  pollTimer = setInterval(() => {
    if (state && state.busy) refresh();
    else if (state && (state.ready || state.queued)) refresh();
  }, 1200);
}

document.addEventListener('DOMContentLoaded', init);

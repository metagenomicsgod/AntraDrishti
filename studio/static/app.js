const state = { config: null, runs: [], detected: [], selectedRun: null, timer: null, downloadId: null, downloadTimer: null, resumeSupported: false, trashSupported: false, recoverySupported: false, lastTrashToken: null, sequenceOverrides: {}, importedMetadata: {}, runConnectionLost: false };

const $ = (selector, root = document) => root.querySelector(selector);
const $$ = (selector, root = document) => [...root.querySelectorAll(selector)];

function toast(message, bad = false) {
  const el = $('#toast');
  el.textContent = message;
  el.style.background = bad ? '#7e2929' : '#143c31';
  el.classList.add('show');
  clearTimeout(el._timer);
  el._timer = setTimeout(() => el.classList.remove('show'), 4200);
}

function formatBytes(bytes) {
  if (!Number.isFinite(bytes) || bytes <= 0) return '0 B';
  const units = ['B', 'KiB', 'MiB', 'GiB', 'TiB'];
  const index = Math.min(Math.floor(Math.log(bytes) / Math.log(1024)), units.length - 1);
  return `${(bytes / 1024 ** index).toFixed(index > 1 ? 1 : 0)} ${units[index]}`;
}

function selectedFilesChanged() {
  const files = [...$('#sequence-file-picker').files];
  const total = files.reduce((sum, file) => sum + file.size, 0);
  $('#selected-file-summary').textContent = files.length ? `${files.length} file${files.length === 1 ? '' : 's'} · ${formatBytes(total)}` : 'No files selected';
  $('#upload-selected').disabled = files.length === 0;
}

// The copy currently in progress, so "Cancel copy" can stop it.
const uploadState = { xhr: null, cancelled: false };

class UploadCancelled extends Error {}

function uploadOne(file, project, onProgress, kind = 'sequence') {
  return new Promise((resolve, reject) => {
    const xhr = new XMLHttpRequest();
    uploadState.xhr = xhr;
    xhr.open('PUT', `/api/uploads?name=${encodeURIComponent(file.name)}&project=${encodeURIComponent(project)}&kind=${encodeURIComponent(kind)}`);
    xhr.setRequestHeader('Content-Type', 'application/octet-stream');
    xhr.upload.onprogress = event => { if (event.lengthComputable) onProgress(event.loaded); };
    xhr.onloadend = () => { if (uploadState.xhr === xhr) uploadState.xhr = null; };
    xhr.onabort = () => reject(new UploadCancelled(`Copy of ${file.name} cancelled`));
    xhr.onerror = () => reject(new Error(`Network error while copying ${file.name}`));
    xhr.onload = () => {
      let result = {};
      try { result = JSON.parse(xhr.responseText || '{}'); } catch { /* handled below */ }
      if (xhr.status >= 200 && xhr.status < 300) resolve(result);
      else reject(new Error(result.error || `Could not copy ${file.name}`));
    };
    xhr.send(file);
  });
}

async function uploadMockTable() {
  const file = $('#mock-file-picker').files[0];
  if (!file) return;
  const project = String($('[name="project_name"]').value || 'studio-import').trim();
  const status = $('#mock-file-summary');
  status.textContent = `Copying ${file.name}...`;
  try {
    const result = await uploadOne(file, project, () => {}, 'table');
    $('[name="mock_expected_composition"]').value = result.path;
    status.textContent = `${file.name} copied`;
    toast('Expected-composition table copied successfully.');
  } catch (error) {
    status.textContent = error.message;
    toast(error.message, true);
  }
}

const GROUP_COLORS = ['#0d5b48', '#c0622b', '#3b5ba5', '#8a4fa3', '#b8902a', '#2f8f9d', '#a83c5a', '#5c6b2e'];

function groupOrder() {
  const order = [];
  Object.values(state.importedMetadata || {}).forEach(row => {
    const group = String(row.group || '').trim();
    if (group && !order.includes(group)) order.push(group);
  });
  return order;
}

function groupColor(group) {
  const index = groupOrder().indexOf(group);
  return index < 0 ? '#8a8f8d' : GROUP_COLORS[index % GROUP_COLORS.length];
}

function renderGroupColumnBox(info) {
  const box = $('#group-column-box');
  if (!box) return;
  if (!info || !info.path) { box.hidden = true; return; }
  const options = (info.candidates || []).map(item => {
    const groups = Object.entries(item.groups || {}).map(([name, count]) => `${name} ${count}`).join(' · ');
    return `<option value="${escapeHtml(item.column)}" ${item.column === info.group_column ? 'selected' : ''}>${escapeHtml(item.column)} — ${escapeHtml(groups)}</option>`;
  });
  if (info.group_column && !(info.candidates || []).some(item => item.column === info.group_column)) {
    options.unshift(`<option value="${escapeHtml(info.group_column)}" selected>${escapeHtml(info.group_column)}</option>`);
  }
  options.unshift(`<option value="__none__" ${info.group_column ? '' : 'selected'}>No study group</option>`);
  $('#group-column-select').innerHTML = options.join('');
  const sizes = Object.entries(info.group_sizes || {});
  $('#group-sizes').innerHTML = sizes.length
    ? sizes.map(([name, count]) => `<span class="group-pill" style="--group-color:${groupColor(name)}">${escapeHtml(name)} <b>${count}</b></span>`).join('')
    : '<span class="recovery-action-note">No group labels found. Choose the column that holds your study groups.</span>';
  box.hidden = false;
}

async function runMetadataImport(path, groupColumn) {
  const result = await api('/api/metadata/import', {
    method: 'POST',
    body: JSON.stringify({ path, sequence_files: sequenceFiles(), analysis_mode: currentMode(), group_column: groupColumn || '' })
  });
  state.sequenceOverrides = {};
  result.sequence_files.forEach(item => { state.sequenceOverrides[item.path] = item; });
  state.importedMetadata = {};
  result.metadata.forEach(row => { state.importedMetadata[row.sample_id] = row; });
  state.metadataImport = {
    path, group_column: result.group_column || '', group_source: result.group_source || '',
    group_sizes: result.group_sizes || {}, candidates: result.group_candidates || [],
  };
  $('[name="metadata_enabled"]').checked = true;
  updateMetadataOptions();
  const validation = await api('/api/validate', { method:'POST', body:JSON.stringify(formPayload()) });
  state.detected = validation.samples;
  renderMetadata(validation.samples);
  renderValidation(validation);
  renderGroupColumnBox(state.metadataImport);
  const warnings = result.warnings.length ? `<ul>${result.warnings.map(item => `<li>${escapeHtml(item)}</li>`).join('')}</ul>` : '';
  const summary = $('#metadata-import-summary');
  summary.className = 'detected';
  const counts = result.field_counts || {};
  const completeness = `<br>Imported values: group ${counts.group || 0}/${result.matched_samples}, subject ${counts.subject_id || 0}/${result.matched_samples}, timepoint ${counts.timepoint || 0}/${result.matched_samples}, notes ${counts.notes || 0}/${result.matched_samples}.`;
  const pairing = result.ion_pairing || {};
  const pairStatus = currentMode() === 'combined_16s_target_panel' ? `<br>Complete Target Species + 16S pairs: <b>${pairing.complete_samples || 0}/${result.matched_samples}</b>.` : '';
  const groupLine = result.group_column ? `<br>Study groups from column <b>${escapeHtml(result.group_column)}</b>${result.group_source === 'detected' ? ' (detected automatically)' : ''}.` : '';
  summary.innerHTML = `<b>${result.matched_samples}</b> biological samples and <b>${result.matched_files}/${result.total_files}</b> sequence files matched.${pairStatus}${groupLine}<br>Recognized: ${escapeHtml(result.columns.join(', '))}${completeness}${warnings}`;
  return result;
}

async function importMetadataFile(file) {
  if (!file) return;
  const project = String($('[name="project_name"]').value || 'studio-import').trim();
  const status = $('#metadata-file-summary');
  status.textContent = `Reading ${file.name}...`;
  try {
    const upload = await uploadOne(file, project, () => {}, 'table');
    await runMetadataImport(upload.path, '');
    status.textContent = `${file.name} imported`;
    toast('Metadata matched to sequence files. Review the study groups before starting.');
  } catch (error) {
    status.textContent = error.message;
    toast(error.message, true);
  }
}

async function changeGroupColumn() {
  const info = state.metadataImport;
  if (!info || !info.path) return;
  const column = $('#group-column-select').value;
  try {
    await runMetadataImport(info.path, column);
    toast(column && column !== '__none__' ? `Study groups now come from "${column}".` : 'Study groups cleared.');
  } catch (error) {
    toast(error.message, true);
  }
}

async function importPastedMetadata() {
  const content = $('#metadata-paste').value.trim();
  if (!content) { toast('Paste metadata rows first.', true); return; }
  const file = new File([content], 'pasted_metadata.tsv', { type:'text/tab-separated-values' });
  await importMetadataFile(file);
}

function addSequencePaths(paths) {
  const textarea = $('[name="sequence_paths"]');
  const existing = textarea.value.split(/\r?\n/).map(value => value.trim()).filter(Boolean);
  const before = new Set(existing.map(line => line.split('|', 1)[0].trim().toLowerCase()));
  const added = paths.filter(path => !before.has(path.toLowerCase()));
  textarea.value = [...existing, ...added].join('\n');
  return added.length;
}

async function scanSequenceFolder() {
  const folder = $('#sequence-folder').value.trim();
  const summary = $('#folder-scan-summary');
  const button = $('#scan-folder');
  if (!folder) { toast('Paste a folder path first.', true); return; }
  button.disabled = true;
  summary.hidden = false;
  summary.className = 'detected';
  summary.textContent = 'Listing sequence files…';
  try {
    const result = await api('/api/scan-folder', { method:'POST', body:JSON.stringify({ folder, recursive:true }) });
    if (!result.files.length) {
      summary.className = 'detected empty';
      summary.textContent = `No FASTQ, FASTA or BAM files were found in ${folder}.`;
      return;
    }
    const added = addSequencePaths(result.files.map(item => item.path));
    const already = result.files.length - added;
    const notes = [];
    if (already) notes.push(`${already} already listed`);
    if (result.skipped_partial) notes.push(`${result.skipped_partial} unfinished .part file${result.skipped_partial === 1 ? '' : 's'} ignored`);
    if (result.truncated) notes.push('listing stopped at 5,000 files; choose a narrower folder');
    summary.innerHTML = `<b>${result.files.length}</b> sequence files (${formatBytes(result.total_bytes)}) found and used in place — nothing copied. <b>${added}</b> added${notes.length ? ' · ' + escapeHtml(notes.join(' · ')) : ''}.`;
    $('#sequence-folder').value = '';
    toast(`${added} sequence file${added === 1 ? '' : 's'} added from the folder.`);
    if (added) await detectSamples();
  } catch (error) {
    summary.className = 'detected empty';
    summary.textContent = error.message;
    toast(error.message, true);
  } finally {
    button.disabled = false;
  }
}

async function uploadSelectedFiles() {
  const input = $('#sequence-file-picker');
  let files = [...input.files];
  if (!files.length) return;
  const project = String($('[name="project_name"]').value || 'studio-import').trim();
  const progress = $('#upload-progress');
  const bar = $('span', progress);
  const label = $('p', progress);
  progress.hidden = false;
  $('#upload-selected').disabled = true;
  uploadState.cancelled = false;
  $('#cancel-upload').hidden = false;
  $('#cancel-upload').disabled = false;
  const imported = [];
  // Skip files already copied (same name and size), so an interrupted copy continues instead of restarting.
  try {
    const check = await api('/api/uploads/existing', { method:'POST', body:JSON.stringify({ project, files:files.map(file => ({ name:file.name, size:file.size })) }) });
    const existing = check.existing || {};
    files = files.filter(file => { if (existing[file.name]) { imported.push(existing[file.name]); return false; } return true; });
  } catch { /* older server: copy everything */ }
  const skipped = imported.length;
  const total = files.reduce((sum, file) => sum + file.size, 0);
  let completed = 0;
  let copied = 0;
  try {
    for (const file of files) {
      if (uploadState.cancelled) throw new UploadCancelled('Copy cancelled');
      label.textContent = `Copying ${file.name}…`;
      const result = await uploadOne(file, project, loaded => {
        const percent = total ? (completed + loaded) * 100 / total : 0;
        bar.style.width = `${Math.min(100, percent)}%`;
        label.textContent = `Copying ${file.name} · ${percent.toFixed(1)}%`;
      });
      completed += file.size;
      copied += 1;
      imported.push(result.path);
      bar.style.width = `${total ? completed * 100 / total : 100}%`;
    }
    const textarea = $('[name="sequence_paths"]');
    const existing = textarea.value.split(/\r?\n/).map(value => value.trim()).filter(Boolean);
    const importedNames = new Set(imported.map(path => path.replace(/\\/g, '/').split('/').pop().toLowerCase()));
    const retained = existing.filter(line => {
      const path = line.split('|', 1)[0].trim();
      const name = path.replace(/\\/g, '/').split('/').pop().toLowerCase();
      return !importedNames.has(name);
    });
    textarea.value = [...new Set([...retained, ...imported])].join('\n');
    label.textContent = `${files.length} file${files.length === 1 ? '' : 's'} copied into the AntraDrishti workspace${skipped ? `; ${skipped} already present and reused` : ''}.`;
    input.value = '';
    selectedFilesChanged();
    toast('Sequence files copied successfully.');
    await detectSamples();
  } catch (error) {
    if (error instanceof UploadCancelled) {
      const kept = copied + skipped;
      label.textContent = `Copy cancelled. ${kept} complete file${kept === 1 ? ' is' : 's are'} kept in the workspace and the partly copied file was removed. `
        + 'Press "Copy selected files" again to continue from where it stopped, or use a local folder in place instead.';
      toast('Copy cancelled.');
    } else {
      label.textContent = error.message;
      toast(error.message, true);
    }
    $('#upload-selected').disabled = false;
  } finally {
    uploadState.xhr = null;
    $('#cancel-upload').hidden = true;
  }
}

function cancelUpload() {
  uploadState.cancelled = true;
  $('#cancel-upload').disabled = true;
  $('#upload-progress p').textContent = 'Cancelling copy…';
  if (uploadState.xhr) uploadState.xhr.abort();
}

async function startAccessionDownload() {
  const accessions = $('#public-accessions').value.split(/\r?\n/).map(value => value.trim()).filter(Boolean);
  const projectName = String($('[name="project_name"]').value || 'SRR33285911-SRR33285921').trim();
  if (!accessions.length) { toast('Enter at least one public run accession.', true); return; }
  const panel = $('#accession-progress');
  panel.hidden = false;
  $('p', panel).textContent = 'Resolving accessions through ENA…';
  $('pre', panel).textContent = '';
  $('span', panel).style.width = '2%';
  $('#download-accessions').disabled = true;
  try {
    const job = await api('/api/downloads', { method:'POST', body:JSON.stringify({ project_name:projectName, accessions, workers:3 }) });
    state.downloadId = job.id;
    clearInterval(state.downloadTimer);
    state.downloadTimer = setInterval(refreshAccessionDownload, 3000);
    await refreshAccessionDownload();
    toast('Public FASTQ download started.');
  } catch (error) {
    $('#download-accessions').disabled = false;
    $('p', panel).textContent = error.message;
    toast(error.message, true);
  }
}

async function refreshAccessionDownload() {
  if (!state.downloadId) return;
  const panel = $('#accession-progress');
  try {
    const job = await api(`/api/downloads/${state.downloadId}`);
    const total = job.total_files || 0;
    const complete = job.completed_files || 0;
    const percent = total ? Math.min(100, complete * 100 / total) : 4;
    $('span', panel).style.width = `${percent}%`;
    $('p', panel).textContent = job.status === 'completed'
      ? `${complete} of ${total} FASTQ files downloaded and verified.`
      : job.status === 'failed'
        ? 'Download stopped with an error. See the log below.'
        : total ? `${complete} of ${total} FASTQ files verified.` : 'Resolving official FASTQ files and sizes…';
    $('pre', panel).textContent = job.log_tail || 'Waiting for ENA…';
    $('pre', panel).scrollTop = $('pre', panel).scrollHeight;
    if (job.status === 'completed') {
      clearInterval(state.downloadTimer);
      const textarea = $('[name="sequence_paths"]');
      const existing = textarea.value.split(/\r?\n/).map(value => value.trim()).filter(Boolean);
      textarea.value = [...new Set([...existing, ...(job.paths || [])])].join('\n');
      $('#download-accessions').disabled = false;
      toast('All public FASTQ files downloaded and verified.');
      await detectSamples();
    } else if (job.status === 'failed') {
      clearInterval(state.downloadTimer);
      $('#download-accessions').disabled = false;
      toast('Public data download failed. Review the download log.', true);
    }
  } catch (error) {
    clearInterval(state.downloadTimer);
    $('#download-accessions').disabled = false;
    toast(error.message, true);
  }
}

async function api(path, options = {}) {
  const response = await fetch(path, { headers: { 'Content-Type': 'application/json' }, ...options });
  const data = await response.json().catch(() => ({}));
  if (!response.ok) throw new Error(data.error || `Request failed (${response.status})`);
  return data;
}

function showView(name) {
  $$('.view').forEach(el => el.classList.toggle('active', el.id === `view-${name}`));
  $$('.nav-link').forEach(el => el.classList.toggle('active', el.dataset.view === name));
  if (name === 'runs') refreshRuns();
  try { localStorage.setItem('antradrishti.currentView.v1', name); } catch { /* ignore */ }
  scrollTo({ top: 0, behavior: 'smooth' });
}

function statusBadge(status) {
  const value = status || 'unknown';
  return `<span class="status ${value}">${value}</span>`;
}

function formatMode(mode) {
  const labels = {generic_16s:'Generic 16S',combined_16s_target_panel:'Combined 16S Community and Target Panel','existing result':'Existing result'};
  labels[['ion','ampliseq','microbiome','health'].join('_')] = labels.combined_16s_target_panel;
  return labels[mode] || mode;
}

function formatDate(value) {
  if (!value) return '—';
  try { return new Intl.DateTimeFormat(undefined, { dateStyle:'medium', timeStyle:'short' }).format(new Date(value)); }
  catch { return value; }
}

function runRow(run) {
  const report = run.report_url ? `<a class="secondary link-button" href="${run.report_url}" target="_blank">Open report</a>${run.portable_report_url ? `<a class="secondary link-button" href="${run.portable_report_url}" download="gut_microbiome_report_portable.html">Portable</a>` : ''}` : `<button class="secondary" data-run="${run.id}" ${run.id.startsWith('existing-') ? 'disabled' : ''}>Monitor</button>`;
  const active = ['running','starting'].includes(run.status);
  const remove = state.trashSupported ? `<button class="danger" data-trash-run="${escapeHtml(run.id)}" ${active ? 'disabled title="Cancel this analysis before removing it"' : ''}>Remove</button>` : '';
  const progress = run.progress || {};
  const progressText = active && Number.isFinite(Number(progress.percent)) ? `<span class="run-progress-percent">${formatPercent(progress.percent)} complete</span>` : '';
  return `<article class="run-row">
    <div><span class="run-name">${escapeHtml(run.name || run.id)}</span><span class="run-meta">${escapeHtml(run.id)}</span></div>
    <div>${escapeHtml(formatMode(run.analysis_mode || ''))}</div>
    <div>${statusBadge(run.status)}${progressText}</div>
    <div><span class="run-meta">${formatDate(run.created_at)}</span></div>
    <div class="run-actions">${report}${remove}</div>
  </article>`;
}

function formatPercent(value) {
  const numeric = Math.max(0, Math.min(100, Number(value) || 0));
  return `${numeric % 1 === 0 ? numeric.toFixed(0) : numeric.toFixed(1)}%`;
}

function progressFromRun(run, trace) {
  if (run.progress && Number(run.progress.total_units) > 0) return run.progress;
  const cleanLog = String(run.log_tail || '')
    .replace(/\x1b\][^\x07]*(?:\x07|\x1b\\)/g, '')
    .replace(/\x1b\[[0-?]*[ -/]*[@-~]/g, '');
  const marker = cleanLog.lastIndexOf('executor >');
  const snapshot = marker >= 0 ? cleanLog.slice(marker) : '';
  let completedUnits = 0;
  let totalUnits = 0;
  let waitingProcesses = 0;
  snapshot.split(/\r?\n/).forEach(rawLine => {
    const line = rawLine.trim();
    if (/^\[[^\]]+\]\s+/.test(line)) {
      const count = line.match(/\|\s*(\d+)\s+of\s+(\d+)/);
      if (count) {
        const completed = Number(count[1]);
        completedUnits += completed;
        totalUnits += Math.max(Number(count[2]), completed);
      } else {
        totalUnits += 1;
      }
      return;
    }
    const waiting = line.match(/Plus\s+(\d+)\s+more\s+process(?:es)?\s+waiting/i);
    if (waiting) waitingProcesses = Number(waiting[1]);
  });
  totalUnits += waitingProcesses;
  if (!totalUnits) {
    completedUnits = Number(trace.completed || 0) + Number(trace.cached || 0);
    totalUnits = ['running','starting'].includes(run.status) ? completedUnits + 1 : completedUnits;
  }
  const percent = run.status === 'completed' ? 100 : totalUnits ? Math.min(99.9, 100 * completedUnits / totalUnits) : 0;
  return {percent, completed_units:completedUnits, total_units:totalUnits, waiting_processes:waitingProcesses, source:'browser_log_fallback', estimated:false};
}

function escapeHtml(value) {
  return String(value ?? '').replace(/[&<>'"]/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;',"'":'&#39;','"':'&quot;'}[c]));
}

async function refreshRuns() {
  try {
    const result = await api('/api/runs');
    state.runs = result.runs;
    const active = state.runs.filter(r => ['running','starting'].includes(r.status)).length;
    $('#metric-runs').textContent = state.runs.length;
    $('#metric-active').textContent = active;
    $('#metric-completed').textContent = state.runs.filter(r => r.status === 'completed').length;
    $('#metric-failed').textContent = state.runs.filter(r => r.status === 'failed').length;
    const empty = '<div class="empty-state">No analyses yet. Start a new analysis to create the first run.</div>';
    $('#dashboard-runs').innerHTML = state.runs.length ? state.runs.slice(0, 4).map(runRow).join('') : empty;
    $('#runs-list').innerHTML = state.runs.length ? state.runs.map(runRow).join('') : empty;
    $$('[data-run]').forEach(button => button.addEventListener('click', () => openRun(button.dataset.run)));
    $$('[data-trash-run]').forEach(button => button.addEventListener('click', () => trashRun(button.dataset.trashRun)));
  } catch (error) { toast(error.message, true); }
}

async function refreshTrash() {
  if (!state.trashSupported) return;
  try {
    const trash = await api('/api/trash');
    if (!trash.items.some(item => item.token === state.lastTrashToken)) {
      state.lastTrashToken = trash.items.length ? trash.items[0].token : null;
    }
    const emptyButton = $('#empty-trash');
    emptyButton.disabled = trash.count === 0;
    emptyButton.textContent = trash.count ? `Empty trash (${trash.count})` : 'Empty trash';
    emptyButton.title = trash.count ? `${formatBytes(trash.bytes)} will be permanently deleted` : 'Trash is empty';
    $('#undo-trash').hidden = !state.lastTrashToken;
  } catch (error) { toast(error.message, true); }
}

async function trashRun(runId) {
  const run = state.runs.find(item => item.id === runId);
  if (!run || ['running','starting'].includes(run.status)) {
    toast('Cancel the running analysis before removing it.', true);
    return;
  }
  const name = run.name || run.id;
  if (!confirm(`Move “${name}” to AntraDrishti Trash?\n\nReports, logs and run-owned outputs will disappear from Runs. Raw FASTQ/BAM inputs and shared Nextflow cache are preserved.`)) return;
  try {
    const removed = await api(`/api/runs/${encodeURIComponent(runId)}/trash`, { method:'POST', body:'{}' });
    state.lastTrashToken = removed.token;
    if (state.selectedRun === runId) {
      state.selectedRun = null;
      $('#run-detail').hidden = true;
      clearInterval(state.timer);
    }
    toast(`“${name}” moved to Trash. Use Undo last removal to restore it.`);
    await refreshRuns();
    await refreshTrash();
  } catch (error) { toast(error.message, true); }
}

async function undoLastTrash() {
  if (!state.lastTrashToken) return;
  try {
    const restored = await api(`/api/trash/${encodeURIComponent(state.lastTrashToken)}/restore`, { method:'POST', body:'{}' });
    state.lastTrashToken = null;
    toast(`“${restored.name || restored.run_id}” restored.`);
    await refreshRuns();
    await refreshTrash();
  } catch (error) { toast(error.message, true); }
}

async function emptyTrash() {
  if (!confirm('Permanently delete every run currently in AntraDrishti Trash?\n\nThis frees their storage and cannot be undone. Raw FASTQ/BAM inputs and shared Nextflow cache are not deleted.')) return;
  try {
    const result = await api('/api/trash', { method:'DELETE' });
    state.lastTrashToken = null;
    toast(`${result.deleted} trashed run(s) permanently deleted; ${formatBytes(result.bytes_reclaimed)} reclaimed.`);
    await refreshTrash();
  } catch (error) { toast(error.message, true); }
}

function currentMode() {
  return $('input[name="analysis_mode"]:checked').value;
}

function sequenceFiles() {
  const byPath = new Map();
  $('[name="sequence_paths"]').value.split(/\r?\n/).map(line => line.trim()).filter(Boolean).forEach(line => {
    const [path, marker] = line.split('|').map(v => v.trim());
    const automaticMarker = currentMode() === 'generic_16s' ? '16s' : '';
    const detected = { path, marker_type: marker || automaticMarker };
    byPath.set(path.replaceAll('\\', '/').toLowerCase(), { ...detected, ...(state.sequenceOverrides[path] || {}) });
  });
  return [...byPath.values()];
}

function metadataRows() {
  return $$('#metadata-table tbody tr[data-sample]').map(row => ({
    ...(state.importedMetadata[row.dataset.sample] || {}),
    sample_id: row.dataset.sample,
    group: $('[data-field="group"]', row).value,
    subject_id: $('[data-field="subject_id"]', row).value,
    timepoint: $('[data-field="timepoint"]', row).value,
    control_type: $('[data-field="control_type"]', row).value,
    notes: $('[data-field="notes"]', row).value
  }));
}

function formPayload() {
  const form = $('#analysis-form');
  const data = new FormData(form);
  const value = name => String(data.get(name) || '').trim();
  const bool = name => Boolean(data.get(name));
  const metadataEnabled = bool('metadata_enabled');
  return {
    project_name: value('project_name'), analysis_mode: currentMode(), read_type: value('read_type'),
    sequence_files: sequenceFiles(), metadata_enabled: metadataEnabled,
    metadata: metadataEnabled ? metadataRows() : [], platform: currentMode() === 'combined_16s_target_panel' ? 'iontorrent' : 'illumina',
    silva_classifier: value('silva_classifier'), primer_status: value('primer_status'), primer_forward: value('primer_forward'), primer_reverse: value('primer_reverse'),
    amplicon_denoiser: value('amplicon_denoiser'), ion_target_strategy: value('ion_target_strategy'), ion_target_results: value('ion_target_results'),
    ion_target_reference: value('ion_target_reference'), ion_target_reference_metadata: value('ion_target_reference_metadata'),
    run_target_function: bool('run_target_function'), ion_target_function_database: value('ion_target_function_database'),
    mock_expected_composition: value('mock_expected_composition'),
    mock_taxonomy_depth: Number(value('mock_taxonomy_depth') || 6),
    mock_min_taxon_detection_rate: Number(value('mock_min_taxon_detection_rate') || 0.8),
    mock_max_bray_curtis: Number(value('mock_max_bray_curtis') || 0.3),
    mock_min_observed_relative_abundance: Number(value('mock_min_observed_relative_abundance') || 0.001),
    run_ancombc2: bool('run_ancombc2'), ancombc2_min_group_size: Number(value('ancombc2_min_group_size') || 5),
    ancombc2_prevalence_cutoff: Number(value('ancombc2_prevalence_cutoff') || 0.1),
    ancombc2_alpha: Number(value('ancombc2_alpha') || 0.05), ancombc2_reference_level: value('ancombc2_reference_level'),
    ancombc2_contrasts: value('ancombc2_contrasts'),
    run_picrust2: bool('run_picrust2'),
    memory_medium: value('memory_medium'), memory_high: value('memory_high'),
    picrust2_max_features: Number(value('picrust2_max_features') || 2000),
    statistics_permutations: Number(value('statistics_permutations') || 999), statistics_group_column: value('statistics_group_column') || 'group',
    diversity_alpha_view: value('diversity_alpha_view') || 'box', diversity_beta_view: value('diversity_beta_view') || 'pcoa'
  };
}

function renderMetadata(samples) {
  const body = $('#metadata-table tbody');
  if (!samples.length) { body.innerHTML = '<tr><td colspan="7" class="empty-cell">No samples detected.</td></tr>'; return; }
  // Same-group samples sit together, groups in the order of the metadata sheet.
  const order = groupOrder();
  const groupOf = sample => String((state.importedMetadata[sample] || {}).group || '').trim();
  const rank = sample => { const index = order.indexOf(groupOf(sample)); return index < 0 ? order.length : index; };
  const sorted = order.length ? [...samples].sort((a, b) => rank(a) - rank(b)) : samples;
  let previousGroup = null;
  body.innerHTML = sorted.map(sample => {
    let heading = '';
    if (order.length && groupOf(sample) !== previousGroup) {
      previousGroup = groupOf(sample);
      const members = sorted.filter(item => groupOf(item) === previousGroup).length;
      heading = `<tr class="group-heading"><td colspan="7"><span class="group-pill" style="--group-color:${groupColor(previousGroup)}">${escapeHtml(previousGroup || 'No group')} <b>${members}</b></span></td></tr>`;
    }
    return heading + metadataRowHtml(sample);
  }).join('');
}

function metadataRowHtml(sample) {
  {
    const imported = state.importedMetadata[sample] || {};
    const control = imported.control_type || 'sample';
    const libraries = Object.values(state.sequenceOverrides).filter(item => String(item.sample_id || '') === String(sample));
    const libraryText = libraries.length ? libraries.map(item => {
      const marker = item.marker_type === 'target_species' ? 'Target Species' : item.marker_type === '16s' ? '16S rRNA' : item.marker_type || 'Assay';
      const barcode = item.barcode ? `BC ${item.barcode}` : 'barcode unavailable';
      return `<span class="library-chip ${escapeHtml(item.marker_type || '')}">${escapeHtml(marker)} · ${escapeHtml(barcode)}</span>`;
    }).join(' ') : '<span class="recovery-action-note">No matched library</span>';
    return `<tr data-sample="${escapeHtml(sample)}">
    <td><b>${escapeHtml(sample)}</b></td>
    <td class="library-cell">${libraryText}</td>
    <td><input data-field="group" placeholder="Not provided" value="${escapeHtml(imported.group || '')}"></td>
    <td><input data-field="subject_id" value="${escapeHtml(imported.subject_id || sample)}"></td>
    <td><input data-field="timepoint" placeholder="Not provided" value="${escapeHtml(imported.timepoint || '')}"></td>
    <td><select data-field="control_type"><option value="sample" ${control === 'sample' ? 'selected' : ''}>Sample</option><option value="negative_control" ${control === 'negative_control' ? 'selected' : ''}>Negative control</option><option value="positive_control" ${control === 'positive_control' ? 'selected' : ''}>Positive control</option><option value="technical_replicate" ${control === 'technical_replicate' ? 'selected' : ''}>Technical replicate</option></select></td>
    <td><input data-field="notes" placeholder="Optional" value="${escapeHtml(imported.notes || '')}"></td>
  </tr>`;
  }
}

function renderValidation(result) {
  const box = $('#validation-box');
  box.hidden = false;
  box.className = `validation-box ${result.valid ? 'valid' : 'invalid'}`;
  const issues = result.issues.length ? `<h3>Required corrections</h3><ul>${result.issues.map(x => `<li>${escapeHtml(x)}</li>`).join('')}</ul>` : '<h3>Configuration passed validation</h3>';
  const warnings = result.warnings.length ? `<details><summary>Optional analysis notes (${result.warnings.length})</summary><ul>${result.warnings.map(x => `<li>${escapeHtml(x)}</li>`).join('')}</ul></details>` : '';
  const ready = result.valid ? '<p><b>Ready:</b> AntraDrishti has everything required to start this analysis.</p>' : '';
  box.innerHTML = `${issues}${ready}<p><b>${result.samples.length}</b> biological samples and <b>${result.libraries.length}</b> assay libraries detected.</p>${warnings}`;
  // Validation follows every import, folder scan and copy, so save the form here too.
  scheduleDraftSave();
}

async function detectSamples() {
  try {
    const payload = formPayload();
    const result = await api('/api/validate', { method:'POST', body:JSON.stringify(payload) });
    state.detected = result.samples;
    renderMetadata(result.samples);
    const libraryText = result.libraries.map(row => `${row.library_id} · ${row.layout} · ${row.marker_type}`).join('<br>');
    const el = $('#detected-samples');
    el.className = result.libraries.length ? 'detected' : 'detected empty';
    el.innerHTML = result.libraries.length ? libraryText : 'No libraries detected.';
    renderValidation(result);
    if (result.libraries.length) await autoDetectPrimers(true);
  } catch (error) { toast(error.message, true); }
}

async function autoDetectPrimers(silent = false) {
  const status = $('#primer-detection');
  status.textContent = 'Inspecting read ends against the curated primer catalogue…';
  $('#detect-primers').disabled = true;
  try {
    const result = await api('/api/detect-primers', { method:'POST', body:JSON.stringify(formPayload()) });
    if (result.detected) {
      $('[name="primer_status"]').value = 'present';
      $('[name="primer_forward"]').value = result.forward.sequence;
      $('[name="primer_reverse"]').value = result.reverse ? result.reverse.sequence : '';
      const forwardPct = (result.forward.confidence * 100).toFixed(1);
      const reversePct = result.reverse ? (result.reverse.confidence * 100).toFixed(1) : '—';
      status.textContent = `${result.forward.name} ${forwardPct}% · ${result.reverse ? result.reverse.name : 'single-end'} ${reversePct}% · ${result.region || 'region unresolved'}`;
      renderValidation(await api('/api/validate', { method:'POST', body:JSON.stringify(formPayload()) }));
      if (!silent) toast('High-confidence primer pair detected and filled automatically.');
    } else if (result.primer_status === 'already_trimmed') {
      $('[name="primer_status"]').value = 'already_trimmed';
      $('[name="primer_forward"]').value = '';
      $('[name="primer_reverse"]').value = '';
      const reads = Number(result.reads_inspected || 0).toLocaleString();
      status.textContent = `Already trimmed · ${reads} 16S reads inspected · no primer sequence detected at read ends`;
      renderValidation(await api('/api/validate', { method:'POST', body:JSON.stringify(formPayload()) }));
      if (!silent) toast('Combined-panel 16S reads classified as already primer-trimmed.');
    } else {
      $('[name="primer_status"]').value = 'auto';
      $('[name="primer_forward"]').value = '';
      $('[name="primer_reverse"]').value = '';
      status.textContent = result.message;
      renderValidation(await api('/api/validate', { method:'POST', body:JSON.stringify(formPayload()) }));
      if (!silent) toast(result.message, true);
    }
  } catch (error) {
    status.textContent = `Primer detection unavailable: ${error.message}`;
    if (!silent) toast(error.message, true);
  } finally {
    $('#detect-primers').disabled = false;
  }
}

async function validateAnalysis() {
  try { renderValidation(await api('/api/validate', { method:'POST', body:JSON.stringify(formPayload()) })); }
  catch (error) { toast(error.message, true); }
}

function preflightKey(payload) {
  const files = (payload.sequence_files || []).map(item => typeof item === 'string' ? item : [item.path, item.marker_type || '', item.sample_id || ''].join('|')).sort();
  return JSON.stringify([payload.analysis_mode, payload.silva_classifier || '', files]);
}

function preflightPercent(value) {
  if (value === undefined || value === null) return '<span class="helper">not checked</span>';
  const pct = Math.round(value * 100);
  return `<span class="pf-bar"><i style="width:${pct}%"></i></span>${pct}%`;
}

function renderPreflight(result) {
  const box = $('#preflight-result');
  box.hidden = false;
  const counts = result.counts || {};
  const level = result.status === 'FAIL' ? 'fail' : result.status === 'WARN' ? 'warn' : '';
  const headline = result.status === 'FAIL'
    ? 'Some libraries do not look like the data this analysis expects.'
    : result.status === 'WARN' ? 'The data look usable, with points to review.' : 'All libraries look as expected.';
  const libraryIssues = result.libraries.filter(item => item.status !== 'PASS');
  // Pair problems explain most library problems, so they come first; the list is capped and the table has everything.
  const findings = [
    ...(result.pair_findings || []).map(item => `<li><b>${item.status}</b> ${escapeHtml(item.message)}</li>`),
    ...libraryIssues.map(item => `<li><b>${item.status}</b> ${escapeHtml(item.library_id)}: ${escapeHtml(item.notes.join('; ') || item.error || '')}</li>`),
  ];
  const pairItems = findings.slice(0, 8);
  const libraryItems = [];
  const more = findings.length > 8 ? `<li>…and ${findings.length - 8} more findings in the table below.</li>` : '';
  const note = result.note ? `<p class="helper">${escapeHtml(result.note)}</p>` : '';
  const rows = [...result.libraries].sort((a, b) => ['FAIL', 'WARN', 'PASS'].indexOf(a.status) - ['FAIL', 'WARN', 'PASS'].indexOf(b.status)).map(item => `
    <tr><td><span class="pf-badge pf-${item.status}">${item.status}</span></td><td title="${escapeHtml(item.path || '')}">${escapeHtml(item.library_id)}</td>
    <td>${escapeHtml(item.sample_id)}</td><td>${item.role === '16s' ? '16S' : item.role === 'target' ? 'Target' : '—'}</td>
    <td>${preflightPercent(item.bacterial_fraction)}</td><td class="num">${item.median_length ? Math.round(item.median_length) : '—'}</td>
    <td class="num">${item.total_reads === null || item.total_reads === undefined ? '≥ ' + (item.sampled_reads || 0) : item.total_reads}</td>
    <td>${escapeHtml(item.notes.join('; ') || item.error || '')}</td></tr>`).join('');
  box.innerHTML = `
    <div class="preflight-summary ${level}"><b>${escapeHtml(result.status)}</b> · ${headline}
      <span class="helper">${counts.PASS || 0} pass · ${counts.WARN || 0} review · ${counts.FAIL || 0} fail · ${result.libraries.length} libraries · ${result.seconds || 0}s</span>
      ${pairItems.length || libraryItems.length ? `<ul>${pairItems.join('')}${libraryItems.join('')}${more}</ul>` : ''}${note}</div>
    <details ${result.status !== 'PASS' ? 'open' : ''}><summary>All libraries</summary>
    <div class="preflight-table-wrap"><table class="preflight-table"><thead><tr><th>Status</th><th>Library</th><th>Sample</th><th>Pool</th><th>Bacterial 16S</th><th>Median length (bp)</th><th>Reads</th><th>Notes</th></tr></thead><tbody>${rows}</tbody></table></div>
    <p class="helper">Bacterial 16S is the share of 300 sampled reads that SILVA classifies as bacterial or archaeal 16S. 16S libraries should be high. Target libraries are a targeted panel and are usually low; a high value can mean the barcode belongs to the 16S pool. "≥" means the file holds at least that many reads.</p></details>`;
}

async function runPreflight() {
  const payload = formPayload();
  const button = $('#run-preflight');
  const progress = $('#preflight-progress');
  const bar = $('span', progress);
  const label = $('p', progress);
  button.disabled = true;
  progress.hidden = false;
  bar.style.width = '2%';
  label.textContent = 'Starting the data check…';
  try {
    const job = await api('/api/preflight', { method:'POST', body:JSON.stringify(payload) });
    let result;
    for (;;) {
      await new Promise(resolve => setTimeout(resolve, 2000));
      result = await api(`/api/preflight/${encodeURIComponent(job.id)}`);
      if (result.state === 'complete') break;
      if (result.state === 'failed') throw new Error(result.error || 'The data check stopped.');
      const sampled = result.total ? result.done / result.total : 0;
      bar.style.width = `${result.state === 'classifying' ? 75 : Math.max(2, sampled * 70)}%`;
      label.textContent = result.state === 'classifying'
        ? `Classifying read samples with SILVA (${result.total} libraries)…`
        : `Sampling reads: ${result.done} of ${result.total} libraries…`;
    }
    bar.style.width = '100%';
    progress.hidden = true;
    result.id = job.id;
    state.preflight = { key: preflightKey(payload), result };
    renderPreflight(result);
    return result;
  } catch (error) {
    label.textContent = error.message;
    toast(error.message, true);
    return null;
  } finally {
    button.disabled = false;
  }
}

async function startAnalysis(event) {
  event.preventDefault();
  const payload = formPayload();
  if (!payload.project_name) { toast('Enter a project name.', true); return; }
  try {
    const validation = await api('/api/validate', { method:'POST', body:JSON.stringify(payload) });
    renderValidation(validation);
    if (!validation.valid) {
      const firstIssue = validation.issues[0] || 'Correct the validation issues before starting.';
      toast(firstIssue, true);
      $('#validation-box').scrollIntoView({ behavior:'smooth', block:'center' });
      return;
    }
    let check = state.preflight && state.preflight.key === preflightKey(payload) ? state.preflight.result : null;
    if (!check) {
      toast('Checking a read sample from every library before starting…');
      $('.preflight-panel').scrollIntoView({ behavior:'smooth', block:'center' });
      check = await runPreflight();
      if (!check) return;
    }
    if (check.status === 'FAIL') {
      $('.preflight-panel').scrollIntoView({ behavior:'smooth', block:'center' });
      const proceed = window.confirm(`The pre-run data check failed for ${check.counts.FAIL} item(s). Results for those libraries are unlikely to be interpretable.\n\nStart the analysis anyway?`);
      if (!proceed) return;
      payload.preflight_acknowledged = true;
    }
    payload.preflight_id = check.id;
    const run = await api('/api/runs', { method:'POST', body:JSON.stringify(payload) });
    toast(`Analysis ${run.name} started.`);
    // The setup is now stored with the run; start the next analysis from a clean form.
    clearTimeout(draftTimer);
    try { localStorage.removeItem(DRAFT_KEY); } catch { /* ignore */ }
    showView('runs');
    setTimeout(() => openRun(run.id), 200);
  } catch (error) { toast(error.message, true); }
}

async function openRun(runId) {
  state.selectedRun = runId;
  $('#run-detail').hidden = false;
  await refreshRunDetail();
  $('#run-detail').scrollIntoView({ behavior:'smooth', block:'start' });
  clearInterval(state.timer);
  state.timer = setInterval(refreshRunDetail, 3000);
}

async function refreshRunDetail() {
  if (!state.selectedRun) return;
  try {
    const run = await api(`/api/runs/${state.selectedRun}`);
    state.runConnectionLost = false;
    const trace = run.trace || {completed:0,cached:0,failed:0,tasks:[]};
    $('#detail-title').textContent = run.name || run.id;
    $('#detail-status').className = `status ${run.status}`;
    $('#detail-status').textContent = run.status;
    $('#detail-completed').textContent = trace.completed;
    $('#detail-cached').textContent = trace.cached;
    $('#detail-failed').textContent = trace.failed;
    const progress = progressFromRun(run, trace);
    const percent = run.status === 'completed' ? 100 : Math.max(0, Math.min(99.9, Number(progress.percent) || 0));
    $('#detail-progress').style.width = `${percent}%`;
    $('#detail-progress-percent').textContent = formatPercent(percent);
    const progressTrack = $('#detail-progress-track');
    progressTrack.setAttribute('aria-valuenow', String(percent));
    const completedUnits = Number(progress.completed_units) || 0;
    const totalUnits = Number(progress.total_units) || 0;
    $('#detail-progress-summary').textContent = totalUnits
      ? `${completedUnits.toLocaleString()} of ${totalUnits.toLocaleString()} planned task units finished${progress.estimated ? ' (estimate)' : ''}.`
      : 'Preparing workflow planâ€¦';
    $('#task-table').innerHTML = trace.tasks.length ? trace.tasks.slice().reverse().map(task => `<tr><td>${escapeHtml(task.process)}</td><td>${escapeHtml(task.name)}</td><td>${statusBadge((task.status || '').toLowerCase())}</td><td>${escapeHtml(task.duration || task.realtime)}</td><td>${escapeHtml(task.memory)}</td></tr>`).join('') : '<tr><td colspan="5" class="empty-cell">Waiting for the first completed Nextflow task…</td></tr>';
    $('#run-log').textContent = run.log_tail || 'No log output yet.';
    $('#open-report').hidden = !run.report_url;
    if (run.report_url) $('#open-report').href = run.report_url;
    $('#open-portable-report').hidden = !run.portable_report_url;
    if (run.portable_report_url) $('#open-portable-report').href = run.portable_report_url;
    const configurationCannotResume = run.recovery?.classification === 'ion_target_mapping_source';
    $('#resume-run').hidden = !state.resumeSupported || !['failed','cancelled'].includes(run.status) || configurationCannotResume;
    $('#cancel-run').hidden = !['running','starting'].includes(run.status);
    renderRecovery(run);
    if (!['running','starting'].includes(run.status)) clearInterval(state.timer);
  } catch (error) {
    $('#detail-status').className = 'status disconnected';
    $('#detail-status').textContent = 'Studio disconnected';
    $('#detail-progress-summary').textContent = 'The live monitor cannot reach AntraDrishti Studio. The displayed percentage is the last confirmed snapshot; Studio will reconnect automatically.';
    $('#engine-status').textContent = 'Studio disconnected';
    $('#engine-status').classList.add('error');
    if (!state.runConnectionLost) toast('Studio connection lost. Reconnecting automaticallyâ€¦', true);
    state.runConnectionLost = true;
  }
}

function renderRecovery(run) {
  const panel = $('#recovery-panel');
  const recovery = run.recovery;
  panel.hidden = !state.recoverySupported || !recovery || !['failed','cancelled'].includes(run.status);
  if (panel.hidden) return;
  $('#recovery-source').textContent = recovery.source === 'deterministic_policy_with_ai_explanation' ? 'Policy + AI explanation' : 'Validated local policy';
  $('#recovery-title').textContent = recovery.title || 'Workflow failure';
  $('#recovery-explanation').textContent = recovery.explanation || '';
  const ai = $('#recovery-ai');
  if (recovery.ai_explanation) {
    const details = recovery.ai_explanation;
    const checks = Array.isArray(details.checks) ? `<ul>${details.checks.map(item => `<li>${escapeHtml(item)}</li>`).join('')}</ul>` : '';
    ai.innerHTML = `<b>AI-assisted explanation</b><br>${escapeHtml(details.summary || details.likely_cause || '')}${checks}${details.caution ? `<i>${escapeHtml(details.caution)}</i>` : ''}`;
    ai.hidden = false;
  } else {
    ai.hidden = true;
    ai.textContent = '';
  }
  const actions = recovery.actions || [];
  $('#recovery-actions').innerHTML = actions.map(action => {
    const permission = action.permission || 'manual';
    if (permission === 'manual' || action.changes_scientific_result) {
      const reason = action.changes_scientific_result ? 'Scientific settings require expert review' : 'Manual correction required';
      return `<span class="secondary">${escapeHtml(action.label)}</span><span class="recovery-action-note">${escapeHtml(reason)}</span>`;
    }
    const className = permission === 'approval_required' ? 'primary' : 'secondary';
    const label = run.auto_recovery_scheduled && permission === 'automatic' ? 'Automatic retry scheduled' : action.label;
    const disabled = run.auto_recovery_scheduled && permission === 'automatic' ? 'disabled' : '';
    return `<button class="${className}" data-recovery-action="${escapeHtml(action.id)}" data-permission="${escapeHtml(permission)}" ${disabled}>${escapeHtml(label)}</button>`;
  }).join('');
  $$('[data-recovery-action]', panel).forEach(button => button.addEventListener('click', () => executeRecovery(button.dataset.recoveryAction, button.dataset.permission)));
  $('#recovery-policy').textContent = `Attempt ${recovery.recovery_attempts || 0} of ${recovery.retry_limit || 2}. Validation is never bypassed. AI cannot execute commands. ${recovery.privacy || ''}`;
}

async function executeRecovery(actionId, permission) {
  if (!state.selectedRun) return;
  let approved = false;
  if (permission === 'approval_required') {
    approved = confirm('AntraDrishti proposes a bounded resource-setting change. The original params.json will be backed up and the action audited. Approve and resume?');
    if (!approved) return;
  } else if (!confirm('Retry this analysis from completed Nextflow tasks?')) return;
  try {
    await api(`/api/runs/${state.selectedRun}/recovery`, {
      method: 'POST', body: JSON.stringify({ action_id: actionId, approved })
    });
    toast('Supervised recovery started. Completed tasks will be reused.');
    await refreshRunDetail();
    clearInterval(state.timer);
    state.timer = setInterval(refreshRunDetail, 3000);
  } catch (error) { toast(error.message, true); }
}

async function cancelRun() {
  if (!state.selectedRun || !confirm('Cancel this running analysis? Completed Nextflow tasks remain resumable.')) return;
  try { await api(`/api/runs/${state.selectedRun}/cancel`, { method:'POST', body:'{}' }); toast('Cancellation requested.'); }
  catch (error) { toast(error.message, true); }
}

async function resumeRun() {
  if (!state.selectedRun || !confirm('Resume this analysis from its completed Nextflow tasks?')) return;
  try {
    await api(`/api/runs/${state.selectedRun}/resume`, { method:'POST', body:'{}' });
    toast('Analysis resumed from cache.');
    await refreshRunDetail();
    clearInterval(state.timer);
    state.timer = setInterval(refreshRunDetail, 3000);
  } catch (error) {
    const message = /\b404\b/.test(error.message)
      ? 'Studio backend is outdated. Restart Studio with ./studio/start-linux.sh --restart, then refresh this page.'
      : error.message;
    toast(message, true);
  }
}

function updateModeOptions() {
  const mode = currentMode();
  $('#amplicon-options').hidden = false;
  $('#ion-options').hidden = mode !== 'combined_16s_target_panel';
}

function updateMetadataOptions() {
  const enabled = $('[name="metadata_enabled"]').checked;
  $('#metadata-editor').hidden = !enabled;
  $('#metadata-disabled').hidden = enabled;
}

// ---- Keep the New analysis form across page refreshes --------------------
// The draft lives in this browser only (localStorage); nothing is sent anywhere.
const DRAFT_KEY = 'antradrishti.newAnalysisDraft.v1';
const VIEW_KEY = 'antradrishti.currentView.v1';
let draftTimer = null;
let draftRestoring = false;

function collectDraft() {
  const fields = {};
  $$('#analysis-form [name]').forEach(el => {
    if (el.type === 'file') return;
    if (el.type === 'radio') { if (el.checked) fields[el.name] = { radio: el.value }; return; }
    fields[el.name] = el.type === 'checkbox' ? { checked: el.checked } : { value: el.value };
  });
  // Edits made in the metadata table are kept with the imported values.
  const importedMetadata = { ...state.importedMetadata };
  if ($('[name="metadata_enabled"]').checked) {
    metadataRows().forEach(row => { importedMetadata[row.sample_id] = row; });
  }
  return {
    saved_at: new Date().toISOString(),
    fields,
    sequence_folder: $('#sequence-folder') ? $('#sequence-folder').value : '',
    sequence_overrides: state.sequenceOverrides,
    imported_metadata: importedMetadata,
    metadata_import: state.metadataImport || null,
    metadata_summary: $('#metadata-import-summary') ? $('#metadata-import-summary').innerHTML : '',
    metadata_summary_class: $('#metadata-import-summary') ? $('#metadata-import-summary').className : '',
    folder_summary: $('#folder-scan-summary') ? $('#folder-scan-summary').innerHTML : '',
    folder_summary_hidden: $('#folder-scan-summary') ? $('#folder-scan-summary').hidden : true,
  };
}

function saveDraft() {
  if (draftRestoring) return;
  try { localStorage.setItem(DRAFT_KEY, JSON.stringify(collectDraft())); } catch { /* storage full or disabled */ }
}

function scheduleDraftSave() {
  clearTimeout(draftTimer);
  draftTimer = setTimeout(saveDraft, 400);
}

function hasDraftContent(draft) {
  const fields = draft.fields || {};
  return Boolean((fields.sequence_paths && fields.sequence_paths.value) || Object.keys(draft.imported_metadata || {}).length
    || (fields.project_name && fields.project_name.value));
}

async function restoreDraft() {
  let draft = null;
  try { draft = JSON.parse(localStorage.getItem(DRAFT_KEY) || 'null'); } catch { draft = null; }
  if (!draft || !hasDraftContent(draft)) return false;
  draftRestoring = true;
  try {
    Object.entries(draft.fields || {}).forEach(([name, saved]) => {
      if ('radio' in saved) {
        const radio = $$(`#analysis-form [name="${CSS.escape(name)}"]`).find(el => el.value === saved.radio);
        if (radio) radio.checked = true;
        return;
      }
      const el = $(`#analysis-form [name="${CSS.escape(name)}"]`);
      if (!el || el.type === 'file') return;
      if ('checked' in saved) el.checked = saved.checked; else el.value = saved.value;
    });
    if ($('#sequence-folder')) $('#sequence-folder').value = draft.sequence_folder || '';
    state.sequenceOverrides = draft.sequence_overrides || {};
    state.importedMetadata = draft.imported_metadata || {};
    state.metadataImport = draft.metadata_import || null;
    renderGroupColumnBox(state.metadataImport);
    const summary = $('#metadata-import-summary');
    if (summary && draft.metadata_summary) { summary.innerHTML = draft.metadata_summary; summary.className = draft.metadata_summary_class || 'detected'; }
    const folder = $('#folder-scan-summary');
    if (folder && draft.folder_summary) { folder.innerHTML = draft.folder_summary; folder.hidden = Boolean(draft.folder_summary_hidden); }
    updateModeOptions();
    updateMetadataOptions();
    if ($('[name="sequence_paths"]').value.trim()) {
      // Re-check the restored files and redraw the sample table (no primer scan, which reads the files).
      const result = await api('/api/validate', { method:'POST', body:JSON.stringify(formPayload()) });
      state.detected = result.samples;
      renderMetadata(result.samples);
      const el = $('#detected-samples');
      el.className = result.libraries.length ? 'detected' : 'detected empty';
      el.innerHTML = result.libraries.length ? result.libraries.map(row => `${escapeHtml(row.library_id)} · ${escapeHtml(row.layout)} · ${escapeHtml(row.marker_type)}`).join('<br>') : 'No libraries detected.';
      renderValidation(result);
    }
    const when = draft.saved_at ? new Date(draft.saved_at).toLocaleString() : 'earlier';
    $('#draft-status').textContent = `Restored your unsaved analysis setup from ${when}.`;
    $('#draft-status').hidden = false;
    return true;
  } catch (error) {
    toast(`Could not fully restore the previous setup: ${error.message}`, true);
    return false;
  } finally {
    draftRestoring = false;
  }
}

function clearDraft() {
  if (!window.confirm('Clear the New analysis form? Selected files, imported metadata and settings will be removed from this page. Files already copied into the workspace are not deleted.')) return;
  try { localStorage.removeItem(DRAFT_KEY); } catch { /* ignore */ }
  window.onbeforeunload = null;
  location.reload();
}

async function init() {
  $$('[data-view]').forEach(button => button.addEventListener('click', () => showView(button.dataset.view)));
  $$('[data-go]').forEach(button => button.addEventListener('click', () => showView(button.dataset.go)));
  $$('input[name="analysis_mode"]').forEach(input => input.addEventListener('change', updateModeOptions));
  $('[name="metadata_enabled"]').addEventListener('change', updateMetadataOptions);
  $('#detect-samples').addEventListener('click', detectSamples);
  $('#detect-primers').addEventListener('click', () => autoDetectPrimers(false));
  $('#sequence-file-picker').addEventListener('change', selectedFilesChanged);
  $('#mock-file-picker').addEventListener('change', uploadMockTable);
  $('#metadata-file-picker').addEventListener('change', event => importMetadataFile(event.target.files[0]));
  $('#import-pasted-metadata').addEventListener('click', importPastedMetadata);
  $('#group-column-select').addEventListener('change', changeGroupColumn);
  $('#upload-selected').addEventListener('click', uploadSelectedFiles);
  $('#cancel-upload').addEventListener('click', cancelUpload);
  $('#scan-folder').addEventListener('click', scanSequenceFolder);
  $('#run-preflight').addEventListener('click', runPreflight);
  $('#sequence-folder').addEventListener('keydown', event => { if (event.key === 'Enter') { event.preventDefault(); scanSequenceFolder(); } });
  $('#download-accessions').addEventListener('click', startAccessionDownload);
  $('#validate-analysis').addEventListener('click', validateAnalysis);
  $('#analysis-form').addEventListener('submit', startAnalysis);
  $('#resume-run').addEventListener('click', resumeRun);
  $('#cancel-run').addEventListener('click', cancelRun);
  $('#undo-trash').addEventListener('click', undoLastTrash);
  $('#empty-trash').addEventListener('click', emptyTrash);
  try {
    const [health, config] = await Promise.all([api('/api/health'), api('/api/config')]);
    state.config = config;
    state.resumeSupported = (health.features || []).includes('resume_run');
    state.trashSupported = (health.features || []).includes('trash_runs');
    state.recoverySupported = (health.features || []).includes('supervised_recovery');
    const engine = $('#engine-status');
    const runnable = health.nextflow || (health.wsl_distros || []).some(x => x !== 'docker-desktop');
    if (!state.resumeSupported) {
      engine.textContent = 'Backend restart required';
      engine.classList.add('error');
    } else {
      engine.textContent = runnable ? 'Workflow engine ready' : 'GUI ready · start from Ubuntu for analysis';
      engine.classList.add(runnable ? 'ready' : 'error');
    }
    if (config.defaults.silva_classifier) $('[name="silva_classifier"]').value = config.defaults.silva_classifier;
    if (config.defaults.ion_target_reference) $('[name="ion_target_reference"]').value = config.defaults.ion_target_reference;
    if (config.defaults.ion_target_reference_metadata) $('[name="ion_target_reference_metadata"]').value = config.defaults.ion_target_reference_metadata;
    if (config.defaults.ion_target_function_database) $('[name="ion_target_function_database"]').value = config.defaults.ion_target_function_database;
  } catch (error) { $('#engine-status').textContent = 'Backend unavailable'; $('#engine-status').classList.add('error'); }
  updateModeOptions();
  updateMetadataOptions();
  await restoreDraft();
  // Save as the user types or changes anything, and once more when the page is left.
  $('#analysis-form').addEventListener('input', scheduleDraftSave);
  $('#analysis-form').addEventListener('change', scheduleDraftSave);
  $('#sequence-folder').addEventListener('input', scheduleDraftSave);
  $('#clear-draft').addEventListener('click', clearDraft);
  window.addEventListener('pagehide', saveDraft);
  document.addEventListener('visibilitychange', () => { if (document.visibilityState === 'hidden') saveDraft(); });
  window.addEventListener('beforeunload', event => {
    saveDraft();
    if (uploadState.xhr) { event.preventDefault(); event.returnValue = ''; }  // a copy is running: ask before leaving
  });
  try {
    const view = localStorage.getItem(VIEW_KEY);
    if (view && $(`[data-view="${CSS.escape(view)}"]`)) showView(view);
  } catch { /* ignore */ }
  refreshRuns();
  refreshTrash();
}

init();

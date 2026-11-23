const data = window.CORPUS_DATA;
const canvas = document.getElementById('method-canvas');
const context = canvas.getContext('2d');
const tooltip = document.getElementById('tooltip');
const sceneFrame = document.getElementById('scene-frame');
const methods = data.methods;
const state = {
  yaw: -0.67,
  pitch: -0.42,
  zoom: 1,
  panX: 0,
  panY: 0,
  selectedIndex: 0,
  hoveredIndex: -1,
};

let width = 0;
let height = 0;
let projectedPoints = [];
let dragState = null;
let pinchDistance = 0;
const pointers = new Map();

const clamp = (value, minimum, maximum) => Math.min(maximum, Math.max(minimum, value));

function positionMethods() {
  const groups = new Map();
  methods.forEach((method, index) => {
    const key = `${method.x},${method.y},${method.z}`;
    if (!groups.has(key)) groups.set(key, []);
    groups.get(key).push(index);
  });

  const positions = new Array(methods.length);
  groups.forEach((indices) => {
    indices.forEach((index, localIndex) => {
      const method = methods[index];
      if (indices.length === 1) {
        positions[index] = { x: method.x, y: method.y, z: method.z };
        return;
      }
      const angle = localIndex * 2.399963 + 0.35;
      const radius = 0.23 * Math.sqrt((localIndex + 0.5) / indices.length);
      positions[index] = {
        x: method.x + Math.cos(angle) * radius,
        y: method.y + Math.sin(angle) * radius,
        z: method.z + ((localIndex % 3) - 1) * 0.1,
      };
    });
  });
  return positions;
}

const methodPositions = positionMethods();

function project(point) {
  const cosYaw = Math.cos(state.yaw);
  const sinYaw = Math.sin(state.yaw);
  const cosPitch = Math.cos(state.pitch);
  const sinPitch = Math.sin(state.pitch);
  const rotatedX = point.x * cosYaw - point.z * sinYaw;
  const rotatedZ = point.x * sinYaw + point.z * cosYaw;
  const rotatedY = point.y * cosPitch - rotatedZ * sinPitch;
  const depth = point.y * sinPitch + rotatedZ * cosPitch;
  const baseScale = Math.min(width / 4.9, height / 4.6);
  const perspective = 5.2 / (5.2 + depth);
  const scale = baseScale * state.zoom * perspective;
  return {
    x: width / 2 + state.panX + rotatedX * scale,
    y: height * 0.48 + state.panY - rotatedY * scale,
    depth,
    perspective,
  };
}

function drawEdge(start, end, color = 'rgba(70, 90, 80, 0.42)', lineWidth = 1.8) {
  const a = project(start);
  const b = project(end);
  context.beginPath();
  context.moveTo(a.x, a.y);
  context.lineTo(b.x, b.y);
  context.strokeStyle = color;
  context.lineWidth = lineWidth;
  context.stroke();
}

function drawCube() {
  const bound = 1.27;
  const corners = [
    { x: -bound, y: -bound, z: -bound }, { x: bound, y: -bound, z: -bound },
    { x: bound, y: bound, z: -bound }, { x: -bound, y: bound, z: -bound },
    { x: -bound, y: -bound, z: bound }, { x: bound, y: -bound, z: bound },
    { x: bound, y: bound, z: bound }, { x: -bound, y: bound, z: bound },
  ];
  const edges = [
    [0, 1], [1, 2], [2, 3], [3, 0], [4, 5], [5, 6], [6, 7], [7, 4],
    [0, 4], [1, 5], [2, 6], [3, 7],
  ];
  edges.forEach(([a, b]) => drawEdge(corners[a], corners[b]));

  [-0.5, 0, 0.5].forEach((offset) => {
    drawEdge({ x: -bound, y: offset, z: -bound }, { x: bound, y: offset, z: -bound }, 'rgba(70, 90, 80, 0.16)', 1);
    drawEdge({ x: -bound, y: -bound, z: offset }, { x: bound, y: -bound, z: offset }, 'rgba(70, 90, 80, 0.16)', 1);
    drawEdge({ x: offset, y: -bound, z: -bound }, { x: offset, y: bound, z: -bound }, 'rgba(70, 90, 80, 0.16)', 1);
  });

  drawEdge({ x: -bound, y: -1.36, z: -1.36 }, { x: bound, y: -1.36, z: -1.36 }, 'rgba(8, 119, 90, 0.9)', 2.6);
  drawEdge({ x: -1.36, y: -bound, z: -1.36 }, { x: -1.36, y: bound, z: -1.36 }, 'rgba(8, 119, 90, 0.9)', 2.6);
  drawEdge({ x: 1.36, y: -1.36, z: -bound }, { x: 1.36, y: -1.36, z: bound }, 'rgba(8, 119, 90, 0.9)', 2.6);
}

function drawAxisText(text, point, offsetX = 0, offsetY = 0, align = 'center', title = false) {
  const projected = project(point);
  context.font = `${title ? 600 : 500} ${title ? 10 : 11}px "DM Mono", ui-monospace, monospace`;
  context.textAlign = align;
  context.textBaseline = 'middle';
  context.fillStyle = title ? '#08775a' : '#3f5148';
  const textWidth = context.measureText(text).width;
  const horizontalMargin = align === 'center' ? textWidth / 2 + 8 : align === 'right' ? textWidth + 8 : 8;
  const maximumX = align === 'center' ? width - textWidth / 2 - 8 : align === 'right' ? width - 8 : width - textWidth - 8;
  const labelX = clamp(projected.x + offsetX, horizontalMargin, maximumX);
  const labelY = clamp(projected.y + offsetY, 14, height - 14);
  context.fillText(text, labelX, labelY);
}

function drawAxes() {
  drawAxisText('Non-relativistic', { x: -1.08, y: -1.39, z: -1.39 }, 0, 20);
  drawAxisText('Relativistic', { x: 1.08, y: -1.39, z: -1.39 }, 0, 20);
  drawAxisText('RELATIVITY', { x: 0, y: -1.39, z: -1.39 }, 0, 38, 'center', true);

  drawAxisText('Molecular', { x: -1.39, y: -1.08, z: -1.39 }, -13, 0, 'right');
  drawAxisText('Periodic (PBC)', { x: -1.39, y: 1.08, z: -1.39 }, -13, 0, 'right');
  drawAxisText('PERIODICITY', { x: -1.39, y: 0, z: -1.39 }, -23, 0, 'right', true);

  drawAxisText('Non-factored ERIs', { x: 1.39, y: -1.39, z: -1.08 }, 18, 12, 'left');
  drawAxisText('Factored ERIs', { x: 1.39, y: -1.39, z: 1.08 }, 18, 12, 'left');
  drawAxisText('ERI FACTORIZATION', { x: 1.39, y: -1.39, z: 0 }, 24, -9, 'left', true);
}

function drawBubble(point) {
  const method = methods[point.index];
  const selected = point.index === state.selectedIndex;
  const hovered = point.index === state.hoveredIndex;
  const radius = (6 + Math.sqrt(method.cases) * 1.05) * point.perspective * Math.sqrt(state.zoom);
  const color = method.dtype === 'c64' ? '#d97706' : '#2563eb';

  context.save();
  context.translate(point.x, point.y);
  context.globalAlpha = 0.93;
  context.beginPath();
  if (method.eri === 'non-factored') {
    context.moveTo(0, -radius);
    context.lineTo(radius, 0);
    context.lineTo(0, radius);
    context.lineTo(-radius, 0);
    context.closePath();
  } else {
    context.arc(0, 0, radius, 0, Math.PI * 2);
  }
  context.fillStyle = color;
  context.fill();
  context.globalAlpha = 1;
  context.strokeStyle = selected || hovered ? '#15221c' : '#ffffff';
  context.lineWidth = selected ? 2.8 : hovered ? 2.2 : 1.5;
  context.stroke();
  if (selected) {
    context.beginPath();
    context.arc(0, 0, radius + 5, 0, Math.PI * 2);
    context.strokeStyle = 'rgba(21, 34, 28, 0.65)';
    context.lineWidth = 1.4;
    context.stroke();
  }
  context.restore();
  return radius;
}

function rectanglesOverlap(a, b) {
  return a.x < b.x + b.width && a.x + a.width > b.x && a.y < b.y + b.height && a.y + a.height > b.y;
}

function drawLabels() {
  const occupied = [];
  const labelOrder = [...projectedPoints].sort((a, b) => a.depth - b.depth);
  context.font = '500 10px "Manrope", system-ui, sans-serif';
  context.textBaseline = 'middle';

  labelOrder.forEach((point) => {
    const method = methods[point.index];
    const textWidth = context.measureText(method.displayName).width;
    const r = point.radius;
    const candidates = [
      [r + 8, -5], [-textWidth - r - 8, -5],
      [r + 8, -r - 16], [-textWidth - r - 8, -r - 16],
      [r + 8, r + 12], [-textWidth - r - 8, r + 12],
      [-textWidth / 2, -r - 22], [-textWidth / 2, r + 17],
      [r + 16, -r - 28], [-textWidth - r - 16, r + 27],
    ];
    let placement = null;
    for (const [dx, dy] of candidates) {
      const rectangle = { x: point.x + dx - 3, y: point.y + dy - 8, width: textWidth + 6, height: 16 };
      const inside = rectangle.x > 6 && rectangle.x + rectangle.width < width - 6 && rectangle.y > 6 && rectangle.y + rectangle.height < height - 6;
      if (inside && !occupied.some((other) => rectanglesOverlap(rectangle, other))) {
        placement = { dx, dy, rectangle };
        break;
      }
    }
    if (!placement) return;
    occupied.push(placement.rectangle);
    const labelX = point.x + placement.dx;
    const labelY = point.y + placement.dy;
    context.beginPath();
    context.moveTo(point.x, point.y);
    context.lineTo(labelX + (placement.dx < 0 ? textWidth : 0), labelY);
    context.strokeStyle = 'rgba(80, 103, 91, 0.55)';
    context.lineWidth = 0.9;
    context.stroke();
    context.fillStyle = point.index === state.selectedIndex ? '#111827' : '#25352d';
    context.textAlign = 'left';
    context.fillText(method.displayName, labelX, labelY);
  });
}

function resizeCanvas() {
  const rectangle = canvas.getBoundingClientRect();
  const ratio = Math.min(window.devicePixelRatio || 1, 2);
  width = rectangle.width;
  height = rectangle.height;
  canvas.width = Math.round(width * ratio);
  canvas.height = Math.round(height * ratio);
  context.setTransform(ratio, 0, 0, ratio, 0, 0);
  render();
}

function render() {
  if (!width || !height) return;
  context.clearRect(0, 0, width, height);
  drawCube();
  drawAxes();
  projectedPoints = methods.map((method, index) => ({ ...project(methodPositions[index]), index }));
  projectedPoints.sort((a, b) => b.depth - a.depth);
  projectedPoints.forEach((point) => {
    point.radius = drawBubble(point);
  });
  drawLabels();
}

function pointAt(event) {
  const rectangle = canvas.getBoundingClientRect();
  const x = event.clientX - rectangle.left;
  const y = event.clientY - rectangle.top;
  return [...projectedPoints].reverse().find((point) => Math.hypot(point.x - x, point.y - y) <= point.radius + 6);
}

function showTooltip(point, event) {
  if (!point) {
    tooltip.hidden = true;
    canvas.style.cursor = dragState ? 'grabbing' : 'grab';
    return;
  }
  const method = methods[point.index];
  tooltip.textContent = `${method.displayName} · ${method.cases} cases\n${method.relativityLabel} · ${method.periodicityLabel}\n${method.eriLabel} (${method.route})`;
  const bounds = sceneFrame.getBoundingClientRect();
  const localX = event.clientX - bounds.left;
  const localY = event.clientY - bounds.top;
  tooltip.style.left = `${clamp(localX + 15, 8, bounds.width - 275)}px`;
  tooltip.style.top = `${clamp(localY + 15, 8, bounds.height - 95)}px`;
  tooltip.hidden = false;
  canvas.style.cursor = 'pointer';
}

function selectMethod(index) {
  state.selectedIndex = (index + methods.length) % methods.length;
  const method = methods[state.selectedIndex];
  document.getElementById('detail-index').textContent = `${String(state.selectedIndex + 1).padStart(2, '0')} / ${methods.length}`;
  document.getElementById('detail-method').textContent = method.displayName;
  document.getElementById('detail-corpus').textContent = method.corpus;
  document.getElementById('detail-cases').textContent = method.cases;
  document.getElementById('detail-route').textContent = `${method.eriLabel} · ${method.route}`;
  document.getElementById('detail-hamiltonian').textContent = method.hamiltonian;
  document.getElementById('detail-representation').textContent = method.representation;
  document.getElementById('detail-suite').textContent = `${method.suite} · ${method.dtype}`;
  document.getElementById('detail-sources').textContent = method.sources;
  document.getElementById('detail-directory').textContent = method.dir;

  const tags = document.getElementById('detail-tags');
  tags.replaceChildren(...[method.orbitalLabel, method.relativityLabel, method.periodicityLabel, method.eriLabel].map((label) => {
    const span = document.createElement('span');
    span.textContent = label;
    return span;
  }));

  document.querySelectorAll('#method-table-body button').forEach((button, buttonIndex) => {
    if (buttonIndex === state.selectedIndex) button.setAttribute('aria-current', 'true');
    else button.removeAttribute('aria-current');
  });
  render();
}

function buildTable() {
  const body = document.getElementById('method-table-body');
  const rows = methods.map((method, index) => {
    const row = document.createElement('tr');
    const methodCell = document.createElement('th');
    methodCell.scope = 'row';
    const button = document.createElement('button');
    button.type = 'button';
    button.textContent = method.displayName;
    button.setAttribute('aria-label', `Select ${method.displayName}, ${method.corpus}`);
    button.addEventListener('click', () => selectMethod(index));
    methodCell.append(button);
    row.append(methodCell);
    [method.orbitalLabel, method.relativityLabel, method.periodicityLabel, method.eriLabel, method.route, method.cases, method.suite].forEach((value) => {
      const cell = document.createElement('td');
      cell.textContent = value;
      row.append(cell);
    });
    return row;
  });
  body.replaceChildren(...rows);
}

function resetView() {
  state.yaw = -0.67;
  state.pitch = -0.42;
  state.zoom = 1;
  state.panX = 0;
  state.panY = 0;
  render();
}

function zoomBy(factor) {
  state.zoom = clamp(state.zoom * factor, 0.6, 2.6);
  render();
}

function currentPinchDistance() {
  const [a, b] = [...pointers.values()];
  return a && b ? Math.hypot(a.x - b.x, a.y - b.y) : 0;
}

canvas.addEventListener('pointerdown', (event) => {
  canvas.focus();
  canvas.setPointerCapture(event.pointerId);
  pointers.set(event.pointerId, { x: event.clientX, y: event.clientY });
  if (pointers.size === 2) {
    pinchDistance = currentPinchDistance();
    dragState = null;
  } else {
    dragState = {
      pointerId: event.pointerId,
      startX: event.clientX,
      startY: event.clientY,
      lastX: event.clientX,
      lastY: event.clientY,
      moved: false,
      panning: event.shiftKey || event.button === 2,
      hit: pointAt(event),
    };
  }
  tooltip.hidden = true;
  event.preventDefault();
});

canvas.addEventListener('pointermove', (event) => {
  if (pointers.has(event.pointerId)) pointers.set(event.pointerId, { x: event.clientX, y: event.clientY });
  if (pointers.size === 2) {
    const distance = currentPinchDistance();
    if (pinchDistance > 0 && distance > 0) zoomBy(distance / pinchDistance);
    pinchDistance = distance;
    return;
  }
  if (dragState && dragState.pointerId === event.pointerId) {
    const dx = event.clientX - dragState.lastX;
    const dy = event.clientY - dragState.lastY;
    if (Math.hypot(event.clientX - dragState.startX, event.clientY - dragState.startY) > 3) dragState.moved = true;
    if (dragState.panning || event.shiftKey) {
      state.panX += dx;
      state.panY += dy;
    } else {
      state.yaw += dx * 0.008;
      state.pitch = clamp(state.pitch + dy * 0.008, -1.25, 0.65);
    }
    dragState.lastX = event.clientX;
    dragState.lastY = event.clientY;
    render();
    return;
  }
  const point = pointAt(event);
  state.hoveredIndex = point ? point.index : -1;
  showTooltip(point, event);
  render();
});

function endPointer(event) {
  if (dragState && dragState.pointerId === event.pointerId && !dragState.moved && dragState.hit) {
    selectMethod(dragState.hit.index);
  }
  pointers.delete(event.pointerId);
  dragState = null;
  pinchDistance = currentPinchDistance();
  canvas.style.cursor = 'grab';
}

canvas.addEventListener('pointerup', endPointer);
canvas.addEventListener('pointercancel', endPointer);
canvas.addEventListener('pointerleave', () => {
  if (!dragState) {
    state.hoveredIndex = -1;
    tooltip.hidden = true;
    render();
  }
});
canvas.addEventListener('contextmenu', (event) => event.preventDefault());

canvas.addEventListener('wheel', (event) => {
  event.preventDefault();
  zoomBy(Math.exp(-event.deltaY * 0.0012));
}, { passive: false });

canvas.addEventListener('keydown', (event) => {
  let handled = true;
  if (event.key === 'ArrowLeft') state.yaw -= 0.1;
  else if (event.key === 'ArrowRight') state.yaw += 0.1;
  else if (event.key === 'ArrowUp') state.pitch = clamp(state.pitch - 0.1, -1.25, 0.65);
  else if (event.key === 'ArrowDown') state.pitch = clamp(state.pitch + 0.1, -1.25, 0.65);
  else if (event.key === '+' || event.key === '=') zoomBy(1.12);
  else if (event.key === '-') zoomBy(1 / 1.12);
  else if (event.key === 'Home' || event.key === '0') resetView();
  else handled = false;
  if (handled) {
    event.preventDefault();
    render();
  }
});

document.querySelectorAll('[data-action]').forEach((button) => {
  button.addEventListener('click', () => {
    const action = button.dataset.action;
    if (action === 'rotate-left') state.yaw -= 0.18;
    if (action === 'rotate-right') state.yaw += 0.18;
    if (action === 'zoom-in') zoomBy(1.18);
    if (action === 'zoom-out') zoomBy(1 / 1.18);
    if (action === 'reset') resetView();
    render();
  });
});

document.getElementById('previous-method').addEventListener('click', () => selectMethod(state.selectedIndex - 1));
document.getElementById('next-method').addEventListener('click', () => selectMethod(state.selectedIndex + 1));

buildTable();
selectMethod(0);
new ResizeObserver(resizeCanvas).observe(canvas);
resizeCanvas();

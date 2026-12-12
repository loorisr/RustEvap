// WASM worker pool: queue, per-group cancellation, recovery after a trap.
//
// - "Priority" calls (callFirst) jump ahead of the queue and may
//   use any worker.
// - Background calls (call, callGroup) only use `size - 1` workers when
//   there are several: one worker stays free for interactive calls.
// - cancelGroup(g) only cancels tasks of group g (e.g. "sweep").
// - If workers keep crashing (missing module, etc.), the pool
//   goes down and rejects background calls instead of looping; the next
//   priority call (a user action) restarts it, without reloading the page.

const WORKER_URL = new URL('./worker.js', import.meta.url);
const MAX_CRASHES = 3;

export class Pool {
  constructor(size) {
    this.size = Math.max(1, size);
    this.bgLimit = this.size > 1 ? this.size - 1 : 1;
    this.workers = [];
    this.queue = [];
    this.nextId = 1;
    this.crashes = 0;
    this.dead = null;
    for (let i = 0; i < this.size; i++) this.workers.push(this.#spawn());
  }

  #spawn() {
    const w = { worker: new Worker(WORKER_URL, { type: 'module' }), busy: null };
    w.worker.onmessage = (ev) => this.#done(w, ev.data);
    w.worker.onerror = (ev) => {
      ev.preventDefault();
      this.#done(w, { id: w.busy?.id, ok: false, error: ev.message || 'worker error', fatal: true });
    };
    return w;
  }

  #done(w, msg) {
    if (w.worker === null) return; // worker already replaced
    const task = w.busy;
    w.busy = null;
    if (msg.ok) this.crashes = 0;
    // Settled first: #fail only knows the tasks that are still running.
    if (task && task.id === msg.id) {
      if (msg.ok) task.resolve(msg.result);
      else task.reject(new Error(msg.error));
    }
    if (msg.fatal) {
      w.worker.terminate();
      w.worker = null;
      this.crashes++;
      const i = this.workers.indexOf(w);
      if (this.crashes >= MAX_CRASHES) {
        this.#fail(new Error(`engine unavailable: ${msg.error || 'repeated worker failure'}`));
        return;
      }
      if (i >= 0) this.workers[i] = this.#spawn();
    }
    this.#pump();
  }

  /** Pool out of service: rejects the queue and all subsequent calls. */
  #fail(err) {
    this.dead = err;
    for (const t of this.queue) t.reject(err);
    this.queue = [];
    for (const w of this.workers) {
      if (w.worker) w.worker.terminate();
      if (w.busy) w.busy.reject(err);
      w.worker = null;
      w.busy = null;
    }
  }

  #pump() {
    for (let i = 0; i < this.workers.length && this.queue.length; i++) {
      const w = this.workers[i];
      if (w.busy || !w.worker) continue;
      const k = this.queue.findIndex((t) => t.priority || i < this.bgLimit);
      if (k < 0) continue;
      const [task] = this.queue.splice(k, 1);
      w.busy = task;
      w.worker.postMessage({ id: task.id, fn: task.fn, args: task.args });
    }
  }

  /** Recreates all workers after the pool went down. */
  restart() {
    for (const w of this.workers) if (w.worker) w.worker.terminate();
    this.dead = null;
    this.crashes = 0;
    this.workers = [];
    for (let i = 0; i < this.size; i++) this.workers.push(this.#spawn());
  }

  #enqueue(task, front) {
    if (this.dead && task.priority) this.restart();
    if (this.dead) { task.reject(this.dead); return; }
    if (front) this.queue.unshift(task); else this.queue.push(task);
    this.#pump();
  }

  #task(fn, args, resolve, reject, extra) {
    return { id: this.nextId++, fn, args, resolve, reject, ...extra };
  }

  /** Background call. */
  call(fn, ...args) {
    return new Promise((resolve, reject) => this.#enqueue(this.#task(fn, args, resolve, reject, {}), false));
  }

  /** Background call attached to a group (cancellable with cancelGroup). */
  callGroup(group, fn, ...args) {
    return new Promise((resolve, reject) => this.#enqueue(this.#task(fn, args, resolve, reject, { group }), false));
  }

  /** Priority call (jumps ahead of the queue, may use all workers). */
  callFirst(fn, ...args) {
    return new Promise((resolve, reject) => this.#enqueue(this.#task(fn, args, resolve, reject, { priority: true }), true));
  }

  /** Cancels group tasks: removed from the queue, or running workers recreated. */
  cancelGroup(group) {
    const err = new Error('cancelled');
    this.queue = this.queue.filter((t) => {
      if (t.group !== group) return true;
      t.reject(err);
      return false;
    });
    this.workers = this.workers.map((w) => {
      if (!w.busy || w.busy.group !== group) return w;
      w.worker.terminate();
      w.busy.reject(err);
      w.worker = null;
      w.busy = null;
      return this.#spawn();
    });
    this.#pump();
  }
}

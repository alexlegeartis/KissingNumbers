// An idle worker may take a whole subtree. An enqueued job owns its input
// buffers. Only the conjunction of all completed jobs can accept the proof.
#include <atomic>
#include <condition_variable>
#include <deque>
#include <functional>
#include <mutex>
#include <thread>

class Subtrees {
  using Job = std::function<bool()>;
  std::deque<Job> queue;
  std::mutex lock;
  std::condition_variable changed;
  int active = 0;
  std::atomic<bool> failed{false};
  std::atomic<int> waiting{0};

  void worker() {
    std::unique_lock<std::mutex> guard(lock);
    for (;;) {
      ++waiting;
      changed.wait(guard, [&] { return failed || !queue.empty() || !active; });
      --waiting;
      if (failed || queue.empty()) return;
      Job job = std::move(queue.front());
      queue.pop_front();
      ++active;
      guard.unlock();
      bool ok = job();
      guard.lock();
      --active;
      if (!ok) failed = true;
      if (failed || !active) changed.notify_all();
    }
  }

public:
  bool cancelled() const { return failed; }
  bool idle() const { return waiting > 0; }

  bool submit(Job job) {
    std::lock_guard<std::mutex> guard(lock);
    // A competing producer may already have filled the idle slots.
    // In that case the caller follows the original recursive path.
    if (failed || int(queue.size()) >= waiting) return false;
    queue.push_back(std::move(job));
    changed.notify_one();
    return true;
  }

  bool run(int threads, Job root) {
    if (threads == 1) return root();
    queue.push_back(std::move(root));
    std::vector<std::thread> pool;
    for (int i = 1; i < threads; ++i) pool.emplace_back([this] { worker(); });
    worker();
    for (auto& t : pool) t.join();
    return !failed && !active && queue.empty();
  }
};

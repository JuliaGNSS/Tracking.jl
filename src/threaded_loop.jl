# The loop that spreads the correlation over threads. It runs on Julia's scheduler, not on
# Polyester's `@batch`, whose workers are pinned to threads 2…N and spin ~15 ms after each
# loop, without a GC safepoint, before they sleep. Called every few ms, as in a receiver,
# they never sleep: every stop-the-world GC waits for their spin to run out, and the
# application's own tasks are left one thread (#278).

# Run `f(i)` for each `i` in `1:num_items` on up to `num_tasks` tasks, or inline, in order
# and without allocating, if that leaves one task. `f` must not yield, as it uses its
# thread's scratch (`_this_thread`).
@inline function _foreach_item(f::F, num_items::Int, num_tasks::Int) where {F}
    num_tasks = min(num_tasks, num_items)
    if num_tasks <= 1
        for i = 1:num_items
            f(i)
        end
    else
        _run_threaded(f, num_items, num_tasks)
    end
    return nothing
end

# The calling task and `num_tasks - 1` spawned ones claim one item after the other, as the
# items' run times differ. A caller that only waited would take up to 2.5 times as long when
# it is Julia's main task, which runs on a thread of its own.
@noinline function _run_threaded(f::F, num_items::Int, num_tasks::Int) where {F}
    next_item = Threads.Atomic{Int}(1)
    run_items() =
        while (i = Threads.atomic_add!(next_item, 1)) <= num_items
            f(i)
        end
    tasks = [Threads.@spawn(run_items()) for _ = 2:num_tasks]
    try
        run_items()
    finally
        # Wait for all, also when an item throws: none may still read the samples afterwards.
        for task in tasks
            try
                wait(task)
            catch
            end
        end
    end
    # Throw an item's own error, as the inline loop does; its cause shows where it failed.
    try
        foreach(wait, tasks)
    catch e
        throw(e.task.result)
    end
    return nothing
end

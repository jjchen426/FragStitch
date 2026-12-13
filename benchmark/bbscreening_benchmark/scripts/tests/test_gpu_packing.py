"""CPU scenarios for memory reservations, namespace ownership, and complete-job dispatch."""
from copy import deepcopy
import json
from pathlib import Path
import tempfile
import time
import unittest
from unittest import mock
import yaml
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmark_model"))
import gpu_packing as memory
from gpu_packing import GpuPacking


class PackingTest(unittest.TestCase):
    def setUp(self):
        temporary=tempfile.TemporaryDirectory();self.addCleanup(temporary.cleanup)
        self.root=Path(temporary.name)
        self.policy={'enabled':True,'max_jobs_per_gpu':3,'max_workers':24,'headroom_mib':8192,'memory_factor':1.35}

    def pack(self,profiles=(),gpus=(0,),**policy):
        return GpuPacking({**self.policy,**policy},list(gpus),4,profiles,cpu_count=112)

    def job(self,name='A',length=65,batch=1,model='rfd'):
        return {'key':(model,name),'batch_size':batch,'total_length':length,'work':self.root,
                'log_path':self.root/f'{name}.log','task':{'command':['unchanged','seed=42','num_designs=100']}}

    def snapshot(self,processes=None,free=81228,parents=None,devices=None,gpus=(0,)):
        return {'at':time.monotonic(),
                'devices':{gpu:{'uuid':f'GPU-{gpu}','total':81920,'free':free,'used':81920-free-692,
                                'util':30,'minor':6+gpu} for gpu in gpus},
                'processes':{gpu:(processes or {}) if gpu==0 else {} for gpu in gpus},
                'parents':parents or {10:1},'local_devices':devices or {10:{6}},'aliases':{}}

    def bind(self,pack,job,pid=10,host=100,memory_mib=2000,free=79228):
        pack.set_pid(job['key'],pid)
        for _ in range(3):
            pack.refresh(self.snapshot({host:memory_mib},free=free,parents={pid:1},devices={pid:{6}}))

    def test_unknown_is_solo_until_new_full_cycle_then_same_or_smaller_only(self):
        pack=self.pack();job=self.job(length=80)
        job['log_path'].write_text('Finished design in old attempt\n')
        before=deepcopy(job)
        pack.refresh(self.snapshot());pack.reserve(job,0);self.bind(pack,job)
        self.assertIsNone(pack.choose(self.job('B',length=80)))
        self.assertEqual(pack.profiles,[])
        with job['log_path'].open('a') as handle:handle.write('Finished design in 0.25 minutes\n')
        pack.refresh(self.snapshot({100:2000},free=79228))
        self.assertEqual(pack.choose(self.job('B',length=70)),0)
        self.assertIsNone(pack.choose(self.job('C',length=81)))
        self.assertTrue(pack.profiles[0]['provisional'])
        self.assertEqual(job,before)
        restored=self.pack(profiles=pack.export()['profiles'])
        self.assertEqual(restored.profiles,[])
        pack.finish(job,0)
        self.assertFalse(pack.profiles[0].get('provisional',False))
        self.assertEqual(pack.profiles[0]['total_length'],80)

    def test_loading_and_growth_reservations_prevent_oversubscription(self):
        profiles=[{'model':'rfd','batch_size':1,'total_length':80,'peak_mib':24000}]
        pack=self.pack(profiles);a=self.job('A',80);b=self.job('B',80);c=self.job('C',80)
        pack.refresh(self.snapshot());pack.reserve(a,0)
        self.assertIsNone(pack.choose(b))
        self.bind(pack,a,memory_mib=2000,free=79228)
        self.assertEqual(pack.choose(b),0)
        pack.reserve(b,0);pack.set_pid(b['key'],20)
        self.assertIsNone(pack.choose(c))
        snap=self.snapshot({100:24000,200:24000},free=33228,parents={10:1,20:1},devices={10:{6},20:{6}})
        for _ in range(3):pack.refresh(snap)
        self.assertIsNone(pack.choose(c))
        self.assertEqual(len(pack.active),2)

    def test_actual_free_includes_driver_reserved_memory(self):
        profile={'model':'rfd','batch_size':1,'total_length':80,'peak_mib':10000}
        pack=self.pack([profile]);a=self.job('A',80);b=self.job('B',80)
        pack.refresh(self.snapshot());pack.reserve(a,0)
        self.bind(pack,a,memory_mib=10000,free=25000)
        # 25k actual free -8,192 headroom -3,500 reserved growth leaves 13,308, below13,500.
        self.assertIsNone(pack.choose(b))

    def test_namespace_delta_requires_two_consistent_samples_and_correct_minor(self):
        pack=self.pack();job=self.job();pack.refresh(self.snapshot());pack.reserve(job,0);pack.set_pid(job['key'],10)
        pack.refresh(self.snapshot({270100:2000},free=79228,devices={10:{0}}))
        self.assertFalse(pack.active[job['key']]['bound'])
        for _ in range(2):pack.refresh(self.snapshot({270100:2000},free=79228))
        self.assertTrue(pack.active[job['key']]['bound'])
        self.assertEqual(pack.bindings[(0,270100)],job['key'])

    def test_ambiguous_external_contexts_block_learning_and_admission(self):
        pack=self.pack();job=self.job();pack.refresh(self.snapshot());pack.reserve(job,0);pack.set_pid(job['key'],10)
        job['log_path'].write_text('Finished design in 0.3 minutes\n')
        for _ in range(3):pack.refresh(self.snapshot({100:2000,200:3000},free=76228))
        self.assertFalse(pack.active[job['key']]['bound'])
        self.assertEqual(pack.profiles,[])
        self.assertIsNone(pack.choose(self.job('B')))
        self.assertEqual(pack.external[0],{100,200})

    def test_direct_namespace_descendants_sum_memory_per_job(self):
        pack=self.pack();job=self.job();pack.refresh(self.snapshot());pack.reserve(job,0);pack.set_pid(job['key'],10)
        snap=self.snapshot({11:1200,12:2300},free=77728,parents={10:1,11:10,12:10},devices={11:{6},12:{6}})
        pack.refresh(snap);pack.refresh(snap)
        self.assertEqual(pack.active[job['key']]['peak'],3500)
        self.assertFalse(pack.external[0])

    def test_lost_binding_query_failure_and_failed_cycle_never_promote(self):
        for failure in ('lost','query','exit','oom'):
            pack=self.pack();job=self.job(failure);pack.refresh(self.snapshot());pack.reserve(job,0);self.bind(pack,job)
            job['log_path'].write_text('Finished design in 0.25 minutes\n')
            pack.refresh(self.snapshot({100:2000},free=79228))
            self.assertTrue(pack.profiles)
            if failure=='lost':pack.refresh(self.snapshot())
            if failure=='query':pack.fail_query(RuntimeError('query failed'))
            if failure=='oom':
                with job['log_path'].open('a') as handle:handle.write('CUDA out of memory\n')
            pack.finish(job,1 if failure=='exit' else 0)
            self.assertEqual(pack.profiles,[])
            self.assertIsNone(pack.choose(self.job('B')))

    def test_native_successful_oom_fallback_is_not_batch_calibration(self):
        pack=self.pack();job=self.job(model='boltzgen',batch=100)
        pack.refresh(self.snapshot());pack.reserve(job,0);self.bind(pack,job)
        job['log_path'].write_text('out of memory\n'+'x'*70000+'\ncompleted after in-process retry\n')
        pack.finish(job,0)
        self.assertEqual(pack.profiles,[])

    def test_oversized_estimate_can_run_solo_and_cpu_limits_are_bounded(self):
        profile={'model':'rfd','batch_size':1,'total_length':80,'peak_mib':75000}
        pack=self.pack([profile]);job=self.job(length=80)
        pack.refresh(self.snapshot());self.assertEqual(pack.choose(job),0);pack.reserve(job,0)
        self.assertTrue(pack.active[job['key']]['exclusive'])
        self.assertEqual(self.pack(gpus=range(8)).max_workers,24)
        limited=GpuPacking(self.policy,list(range(8)),4,cpu_count=32)
        self.assertEqual(limited.max_workers,7)
        with mock.patch.dict(memory.os.environ,{'ARNOLD_WORKER_CPU':'112'}):
            with mock.patch.object(memory.os,'cpu_count',return_value=120),mock.patch.object(memory.os,'sched_getaffinity',return_value=set(range(116))):
                self.assertEqual(memory.allocated_cpus(),112)

    def test_slots_and_global_limit_apply_even_with_abundant_memory(self):
        profile={'model':'rfd','batch_size':1,'total_length':80,'peak_mib':1000}
        pack=self.pack([profile]);pack.refresh(self.snapshot())
        for index in range(3):
            job=self.job(str(index),80);self.assertEqual(pack.choose(job),0)
            pack.reserve(job,0);pack.set_pid(job['key'],10+index)
            pids={10+i:1000 for i in range(index+1)}
            pack.refresh(self.snapshot(pids,free=81228-1000*len(pids),
                                       parents={pid:1 for pid in pids},devices={pid:{6} for pid in pids}))
        self.assertIsNone(pack.choose(self.job('fourth',80)))
        limited=self.pack([profile],gpus=(0,1),max_workers=1)
        limited.refresh(self.snapshot(gpus=(0,1)));limited.reserve(self.job('first',80),0)
        self.assertIsNone(limited.choose(self.job('other_gpu',80)))
        self.assertIsNone(limited.estimate(self.job('different_batch',80,batch=2)))

    def test_process_telemetry_and_export_are_serializable(self):
        pack=self.pack();job=self.job();pack.refresh(self.snapshot());pack.reserve(job,0);self.bind(pack,job)
        path=self.root/'process.csv';pack.log_processes(path,'now','rfd')
        self.assertIn('A',path.read_text())
        yaml.safe_dump(pack.export());json.dumps(pack.export())


class WholeJobIntegrationTest(unittest.TestCase):
    def fixture(self):
        import test_benchmark_scheduler as source
        case=source.SchedulerTest(methodName='runTest');case.setUp();self.addCleanup(case.doCleanups)
        return source.scheduler,case

    def test_interrupted_partial_owners_archive_and_restart_without_packing(self):
        for model in ("rfd4", "boltzgen", "rfd"):
            for status in (None, "generating"):
                with self.subTest(model=model, status=status):
                    scheduler, case = self.fixture()
                    case.config.update(models=[model], gpu_packing={"enabled": False})
                    job = case.task(model)
                    extension = "pdb" if model == "rfd" else "cif"
                    task = job["task"]
                    task["generated_glob"] = str(job["work"] / f"design_*.{extension}")
                    job["paths"][0].write_text(yaml.safe_dump(task))
                    companion = "trb" if model == "rfd" else extension
                    partial = job["work"] / f"design_0.{companion}"
                    partial.write_text("partial owned evidence")
                    original = job["paths"][0].read_bytes()
                    if status is not None:
                        record = dict.fromkeys(scheduler.FIELDS, "")
                        record.update(model=model, task_id=job["key"][1], status=status)
                        with (case.root / "_work/taskexecution.csv").open("w", newline="") as handle:
                            writer = scheduler.csv.DictWriter(handle, fieldnames=scheduler.FIELDS)
                            writer.writeheader()
                            writer.writerow(record)
                    generated = []
                    def generate(owner, *_):
                        generated.append(owner["key"])
                        self.assertFalse(partial.exists())
                        self.assertIn(b"partial owned evidence", [path.read_bytes()
                            for path in (case.root / "archive").rglob("*") if path.is_file()])
                        self.assertEqual(owner["task"]["command"], task["command"])
                        return 0
                    with (mock.patch.object(scheduler, "rfd_environment", return_value={"returncode": 0}) as environment,
                          mock.patch.object(scheduler, "prepare_rfd_cache", return_value=0)):
                        self.assertEqual(case.run_mocked(generate, lambda *_: (0, True)), 0)
                    self.assertEqual(generated, [job["key"]])
                    self.assertEqual(environment.call_count, int(model == "rfd"))
                    self.assertEqual(job["paths"][0].read_bytes(), original)
                    state = yaml.safe_load((case.root / "run.yaml").read_text())
                    self.assertEqual(state["stage"], "complete")

    def test_failed_rfd4_partial_oom_archives_before_restarting_at_lower_batch(self):
        scheduler, case = self.fixture()
        case.config.update(models=["rfd4"], gpu_packing={"enabled": False})
        job = case.task("rfd4")
        task = job["task"]
        task.update(command=["model-python", "batch_size=100", "num_replicates=100",
                             "skip_existing=true", "seed=42"],
                    generated_glob=str(job["work"] / "design_*.cif"))
        job["paths"][0].write_text(yaml.safe_dump(task))
        partial = job["work"] / "design_0.cif"
        partial.write_text("partial OOM evidence")
        attempts = job["work"] / "generation_attempts.yaml"
        attempts.write_text(yaml.safe_dump([{"cuda_oom": True, "batch_size": 100}]))
        original = job["paths"][0].read_bytes()
        original_attempts = attempts.read_bytes()
        record = dict.fromkeys(scheduler.FIELDS, "")
        record.update(model="rfd4", task_id=job["key"][1], status="failed", model_returncode=1)
        self.assertTrue(scheduler.resume_rfd4_oom(job, record, case.root, apply=False))
        self.assertEqual(job["paths"][0].read_bytes(), original)
        self.assertEqual(attempts.read_bytes(), original_attempts)
        self.assertTrue(partial.exists())
        with (case.root / "_work/taskexecution.csv").open("w", newline="") as handle:
            writer = scheduler.csv.DictWriter(handle, fieldnames=scheduler.FIELDS)
            writer.writeheader()
            writer.writerow(record)
        generated = []
        def generate(owner, *_):
            generated.append(owner["key"])
            self.assertFalse(partial.exists())
            self.assertIn("batch_size=50", owner["task"]["command"])
            self.assertIn("num_replicates=100", owner["task"]["command"])
            self.assertIn("seed=42", owner["task"]["command"])
            return 0
        self.assertEqual(case.run_mocked(generate, lambda *_: (0, True)), 0)
        self.assertEqual(generated, [job["key"]])
        archived = [path.read_bytes() for path in (case.root / "archive").rglob("*") if path.is_file()]
        self.assertIn(b"partial OOM evidence", archived)
        self.assertIn(original_attempts, archived)
        self.assertIn(original, archived)
        self.assertEqual(yaml.safe_load(job["paths"][0].read_text())["batch_size"], 50)
        self.assertEqual(yaml.safe_load((case.root / "run.yaml").read_text())["stage"], "complete")

    def test_completed_and_analysis_only_owners_reuse_outputs_without_generation(self):
        for model in ("rfd4", "boltzgen", "rfd"):
            for status in ("complete", "generation_complete", "analyzing"):
                with self.subTest(model=model, status=status):
                    scheduler, case = self.fixture()
                    case.config.update(models=[model], gpu_packing={"enabled": False})
                    job = case.task(model)
                    task = job["task"]
                    task["generated_glob"] = str(job["work"] / "design_*.pdb")
                    job["paths"][0].write_text(yaml.safe_dump(task))
                    (job["work"] / "design_0.pdb").write_text("saved output")
                    original = job["paths"][0].read_bytes()
                    record = dict.fromkeys(scheduler.FIELDS, "")
                    record.update(model=model, task_id=job["key"][1], status=status,
                                  model_returncode=0)
                    with (case.root / "_work/taskexecution.csv").open("w", newline="") as handle:
                        writer = scheduler.csv.DictWriter(handle, fieldnames=scheduler.FIELDS)
                        writer.writeheader()
                        writer.writerow(record)
                    with (mock.patch.object(scheduler, "generate") as generate,
                          mock.patch.object(scheduler, "analyze", return_value=(0, True)) as analyze,
                          mock.patch.object(scheduler, "rfd_environment") as environment,
                          mock.patch.object(scheduler, "occupied_gpus", return_value=set()),
                          mock.patch.object(scheduler, "resources", return_value=100),
                          mock.patch.object(scheduler.signal, "signal")):
                        self.assertEqual(scheduler.run(case.config,
                                         analysis_script=case.root / "analysis.py"), 0)
                    generate.assert_not_called()
                    environment.assert_not_called()
                    self.assertEqual(analyze.call_count, 0 if status == "complete" else 1)
                    self.assertEqual(job["paths"][0].read_bytes(), original)

    def test_rfd4_and_boltzgen_remain_single_owner_with_packing_enabled(self):
        import threading
        for model in ("rfd4", "boltzgen"):
            with self.subTest(model=model):
                scheduler, case = self.fixture()
                case.config.update(models=[model, "rfd"], cpu_threads=4,
                                   gpu_packing={"enabled": True, "max_jobs_per_gpu": 3,
                                                "max_workers": 24})
                originals = {}
                for name in ("first", "second"):
                    job = case.task(model, name=name)
                    originals[name] = job["paths"][0].read_bytes()
                lock = threading.Lock()
                active, maximum, calls = [0], [0], []

                def generate(job, gpu, *_):
                    with lock:
                        active[0] += 1
                        maximum[0] = max(maximum[0], active[0])
                        calls.append((job["complex_id"], gpu))
                    time.sleep(0.04)
                    with lock:
                        active[0] -= 1
                    return 0

                with (mock.patch.object(memory, "allocated_cpus", return_value=112),
                      mock.patch.object(scheduler, "query_snapshot") as packed_query,
                      mock.patch.object(scheduler, "occupied_gpus", return_value=set()),
                      mock.patch.object(scheduler, "resources", return_value=100),
                      mock.patch.object(scheduler, "generate", side_effect=generate),
                      mock.patch.object(scheduler, "analyze", return_value=(0, True)),
                      mock.patch.object(scheduler.signal, "signal")):
                    self.assertEqual(scheduler.run(case.config,
                                     analysis_script=case.root / "analysis.py"), 0)
                packed_query.assert_not_called()
                self.assertEqual(maximum[0], 1)
                self.assertEqual(calls, [("first", 0), ("second", 0)])
                for name, original in originals.items():
                    self.assertEqual((case.root / "_work" / model / name /
                                      "A108.task.yaml").read_bytes(), original)

    def test_rfd_runtime_libraries_do_not_leak_into_other_models_or_analysis(self):
        scheduler, _ = self.fixture()
        config = {"runtime_environment": {"rfd": {
            "LD_LIBRARY_PATH_prefix": ["/rfd/cuda"], "DGLBACKEND": "pytorch"}}}
        with mock.patch.dict(scheduler.os.environ,
                             {"LD_LIBRARY_PATH": "/rfd/cuda:/system/cuda"}, clear=True):
            environment = scheduler.runtime_environment("rfd", config)
            self.assertEqual(environment["LD_LIBRARY_PATH"], "/rfd/cuda:/system/cuda")
            self.assertEqual(environment["DGLBACKEND"], "pytorch")
            for model in ("rfd4", "boltzgen", "analysis"):
                environment = scheduler.runtime_environment(model, config)
                self.assertEqual(environment["LD_LIBRARY_PATH"], "/system/cuda")
                self.assertNotIn("DGLBACKEND", environment)

    def test_restored_profiles_wait_for_fresh_cycle_before_colocating_whole_jobs(self):
        import threading
        scheduler,case=self.fixture()
        case.config.update(cpu_threads=4,gpu_packing={'enabled':True,'poll_seconds':0.01,
                            'max_jobs_per_gpu':3,'max_workers':24,'headroom_mib':8192,'memory_factor':1.35})
        (case.root/'settings.yaml').write_text(yaml.safe_dump(case.config))
        (case.root/'run.yaml').write_text(yaml.safe_dump({'gpu_packing':{'profiles':[
            {'model':'rfd','batch_size':1,'total_length':105,'peak_mib':1000}]}}))
        originals={}
        for index,name in enumerate(('first','second')):
            job=case.task('rfd',name=name,hotspot='A41')
            task=job['task'];task.update(batch_size=1,generated_glob=str(job['work']/'design_*.pdb'))
            task['command']=['model-python','native-wrapper','inference.seed=42','inference.num_designs=100']
            job['paths'][0].write_text(yaml.safe_dump(task));originals[name]=task['command'][:]
        live={};lock=threading.Lock();second=threading.Event();calls=[];maximum=[0]
        fresh_cycle=threading.Event();samples=[0];premature=[]
        def generate(job,gpu,events,*_):
            name=job['complex_id'];pid=10 if name=='first' else 20
            with lock:
                live[pid]=(job,gpu);calls.append((name,job['task']['command'][:],gpu));maximum[0]=max(maximum[0],len(live))
            events.put((job['key'],pid))
            if name=='second':
                premature.append(not fresh_cycle.is_set());second.set()
            ok=second.wait(7)
            with lock:live.pop(pid,None)
            return 0 if ok else 1
        def snapshot():
            with lock:current=dict(live)
            if 10 in current and not fresh_cycle.is_set():
                samples[0]+=1
                if samples[0]>=6:
                    fresh_cycle.set()
                    current[10][0]['log_path'].write_text('Finished design in 0.25 minutes\n')
            return {'at':time.monotonic(),'devices':{0:{'uuid':'GPU0','minor':6,'total':81920,
                    'free':81228-2000*len(current),'used':2000*len(current),'util':30}},
                    'processes':{0:{pid+1000:2000 for pid in current}},
                    'parents':{pid:1 for pid in current},'local_devices':{pid:{6} for pid in current},'aliases':{}}
        with (mock.patch.object(scheduler,'query_snapshot',side_effect=snapshot),
              mock.patch.object(scheduler,'resources',return_value=100),
              mock.patch.object(scheduler,'rfd_environment',return_value={'returncode':0}),
              mock.patch.object(scheduler,'prepare_rfd_cache',return_value=0),
              mock.patch.object(scheduler,'generate',side_effect=generate),
              mock.patch.object(scheduler,'analyze',return_value=(0,True)),mock.patch.object(scheduler.signal,'signal')):
            self.assertEqual(scheduler.run({**case.config, 'models':['rfd']}, analysis_script=case.root/'analysis.py'),0)
        self.assertTrue(fresh_cycle.is_set())
        self.assertEqual(premature,[False])
        self.assertEqual(maximum[0],2)
        self.assertEqual(len(calls),2)
        for name,command,gpu in calls:self.assertEqual((command,gpu),(originals[name],0))
        records=scheduler.read_csv(case.root/'_work/taskexecution.csv')
        self.assertEqual(len(records),2);self.assertTrue(all(row['status']=='complete' for row in records))

    def test_partial_guard_checks_later_owned_paths_and_rfd_companions(self):
        scheduler,case=self.fixture()
        for model in ('rfd','rfd4','boltzgen'):
            job=case.task(model,name=model)
            second=job['work']/'second.task.yaml';first=yaml.safe_load(job['paths'][0].read_text())
            first['generated_glob']=str(job['work']/'first_*.pdb' if model=='rfd' else job['work']/'first_*.cif')
            job['paths'][0].write_text(yaml.safe_dump(first))
            other={**first,'generated_glob':str(job['work']/'second_*.pdb' if model=='rfd' else job['work']/'second_*.cif')}
            second.write_text(yaml.safe_dump(other));job['paths'].append(second)
            output=job['work']/('second_42.trb' if model=='rfd' else 'second_0.cif');output.write_text('partial')
            self.assertTrue(scheduler.has_owned_outputs(job))
            if model=='rfd4':
                self.assertFalse(scheduler.resume_rfd4_oom(job,{'model_returncode':1},case.root,apply=False))

    def test_rfd4_outer_oom_archives_partial_outputs_before_batch_backoff(self):
        import queue
        from types import SimpleNamespace
        scheduler,case=self.fixture()
        for partial in (False,True):
            job=case.task('rfd4',name=f'trial_{partial}')
            command=['model-python','batch_size=100','num_replicates=100','skip_existing=true','seed=42']
            task=job['task'];task.update(command=command,generated_glob=str(job['work']/'first_*.cif'))
            job['paths'][0].write_text(yaml.safe_dump(task))
            second=job['work']/'second.task.yaml'
            second.write_text(yaml.safe_dump({**task,'generated_glob':str(job['work']/'second_*.cif')}))
            job['paths'].append(second)
            attempts=[]
            def popen(args,**kwargs):
                attempts.append(args[:])
                code=1 if len(attempts)==1 else 0
                if code:
                    kwargs['stdout'].write(b'CUDA out of memory\n');kwargs['stdout'].flush()
                    if partial:(job['work']/'second_0.cif').write_text('partial')
                elif partial:
                    self.assertFalse((job['work']/'second_0.cif').exists())
                    self.assertIn(b'partial',[path.read_bytes() for path in
                        (case.root/'archive').rglob('*') if path.is_file()])
                return SimpleNamespace(pid=99,wait=lambda:code)
            with mock.patch.object(scheduler.subprocess,'Popen',side_effect=popen):
                self.assertEqual(scheduler.generate(job,0,queue.Queue(),case.root,4),0)
            self.assertEqual(len(attempts),2)
            self.assertIn('batch_size=100',attempts[0])
            self.assertIn('batch_size=50',attempts[1])
            self.assertTrue(all('seed=42' in command and 'num_replicates=100' in command for command in attempts))

if __name__=='__main__':unittest.main()

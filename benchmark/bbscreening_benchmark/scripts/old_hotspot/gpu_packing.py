"""Opt-in admission of complete existing jobs from sampled GPU memory and ownership."""
import csv
import math
import os
from pathlib import Path
import re
import subprocess
import time


def allocated_cpus():
    counts=[os.cpu_count() or 1]
    if hasattr(os,'sched_getaffinity'):counts.append(len(os.sched_getaffinity(0)))
    value=os.environ.get('ARNOLD_WORKER_CPU','')
    if value.isdigit() and int(value)>0:counts.append(int(value))
    return min(counts)


def query_snapshot():
    def query(fields,kind):
        result=subprocess.run(['nvidia-smi',f'--query-{kind}={fields}',
                               '--format=csv,noheader,nounits'],capture_output=True,text=True,
                              timeout=5,check=True)
        return [[value.strip() for value in row] for row in csv.reader(result.stdout.splitlines()) if row]
    minors={}
    for path in Path('/proc/driver/nvidia/gpus').glob('*/information'):
        fields=dict(line.split(':',1) for line in path.read_text().splitlines() if ':' in line)
        if 'GPU UUID' in fields and 'Device Minor' in fields:
            minors[fields['GPU UUID'].strip()]=int(fields['Device Minor'])
    devices={}
    for index,uuid,total,free,used,util in query('index,uuid,memory.total,memory.free,memory.used,utilization.gpu','gpu'):
        devices[int(index)]={'uuid':uuid,'total':float(total),'free':float(free),'used':float(used),
                             'util':float(util),'minor':minors[uuid]}
    by_uuid={device['uuid']:gpu for gpu,device in devices.items()}
    processes={gpu:{} for gpu in devices}
    for uuid,pid,memory in query('gpu_uuid,pid,used_gpu_memory','compute-apps'):
        processes[by_uuid[uuid]][int(pid)]=float(memory)
    parents,local_devices,aliases={},{},{}
    for folder in Path('/proc').iterdir():
        if not folder.name.isdigit():continue
        try:
            fields=dict(line.split(':',1) for line in (folder/'status').read_text().splitlines() if ':' in line)
            pid=int(folder.name);parents[pid]=int(fields['PPid'])
            ids=[int(value) for value in fields.get('NSpid','').split()]
            if len(ids)>1:aliases[ids[0]]=pid
            local_devices[pid]=set()
            for fd in (folder/'fd').iterdir():
                try:target=os.readlink(fd)
                except OSError:continue
                match=re.fullmatch(r'/dev/nvidia(\d+)',target)
                if match:local_devices[pid].add(int(match[1]))
        except (OSError,ValueError,KeyError):continue
    return {'devices':devices,'processes':processes,'parents':parents,'local_devices':local_devices,
            'aliases':aliases,'at':time.monotonic()}


class GpuPacking:
    def __init__(self,policy,gpus,threads,profiles=(),cpu_count=None):
        self.policy=dict(policy);self.gpus=list(gpus)
        self.slots=int(policy.get('max_jobs_per_gpu',3))
        self.headroom=float(policy.get('headroom_mib',8192))
        self.factor=float(policy.get('memory_factor',1.35))
        self.bucket=int(policy.get('size_bucket',32))
        self.interval=float(policy.get('poll_seconds',5))
        self.calibration_designs=int(policy.get('rfd_calibration_designs',1))
        self.utilization=float(policy.get('utilization_target',0))
        cpus=allocated_cpus() if cpu_count is None else cpu_count
        self.max_workers=min(int(policy.get('max_workers',24)),len(gpus)*self.slots,(cpus-threads)//threads)
        if self.max_workers<1 or self.slots<1 or self.bucket<1 or self.factor<1 or self.headroom<0 or self.interval<=0:
            raise ValueError('Invalid GPU packing policy or insufficient generation plus analysis CPU budget')
        self.profiles=[dict(item) for item in profiles if not item.get("provisional")]
        self.active={};self.snapshot=None;self.valid=False;self.error=None
        self.bindings={};self.external={};self.process_peaks={}

    def profile_key(self,job):
        return (job['key'][0],int(job['batch_size']),(int(job['total_length'])-1)//self.bucket)

    def estimate(self,job):
        model,batch,bucket=self.profile_key(job);length=int(job['total_length'])
        eligible=[float(item['peak_mib']) for item in self.profiles
                  if item['model']==model and item['batch_size']==batch
                  and (item['total_length']-1)//self.bucket==bucket and item['total_length']>=length
                  and (not item.get('provisional') or tuple(item['owner']) in self.active
                       and self.active[tuple(item['owner'])]['clean'])]
        return math.ceil(max(eligible)*self.factor) if eligible else None

    def fail_query(self,error):
        self.valid=False;self.error=str(error)
        for entry in self.active.values():entry['clean']=False

    def set_pid(self,key,pid):
        if key in self.active:self.active[key]['pid']=int(pid)

    def local_members(self,entry,snapshot):
        root=entry['pid'];members=set()
        if root is None:return members
        for pid in snapshot['parents']:
            current=pid;seen=set()
            while current and current not in seen:
                if current==root:members.add(pid);break
                seen.add(current);current=snapshot['parents'].get(current,0)
        return members

    def refresh(self,snapshot):
        self.snapshot=snapshot;self.valid=True;self.error=None
        self.external={gpu:set() for gpu in self.gpus}
        for gpu in self.gpus:
            device=snapshot['devices'][gpu];processes=snapshot['processes'].get(gpu,{})
            entries=[entry for entry in self.active.values() if entry['gpu']==gpu]
            # Drop bindings only after the NVML host PID disappears; completed owners remain external.
            for identifier in list(self.bindings):
                if identifier[0]==gpu and identifier[1] not in processes:del self.bindings[identifier]
            members={entry['key']:self.local_members(entry,snapshot) for entry in entries}
            for host_pid in processes:
                if (gpu,host_pid) in self.bindings:continue
                local_pid=snapshot['aliases'].get(host_pid,host_pid)
                owners=[entry for entry in entries if local_pid in members[entry['key']]
                        and device['minor'] in snapshot['local_devices'].get(local_pid,set())]
                if len(owners)==1:self.bindings[(gpu,host_pid)]=owners[0]['key']
            # NVML may expose host PIDs hidden from this container's /proc.
            # The approved fallback uses a sole loading owner and two consistent PID deltas.
            # Device FDs support CUDA liveness; they alone do not identify an exclusive GPU owner.
            pending_candidates=set()
            unbound=[entry for entry in entries if not any(owner==entry['key'] for (g,_),owner in self.bindings.items() if g==gpu)]
            if len(unbound)==1:
                entry=unbound[0]
                new=set(processes)-entry['baseline']-{pid for (g,pid) in self.bindings if g==gpu}
                fd_evidence=any(device['minor'] in snapshot['local_devices'].get(pid,set())
                                for pid in members[entry['key']])
                if len(new)==1 and fd_evidence:
                    candidate=next(iter(new))
                    entry['candidate_samples']=entry['candidate_samples']+1 if entry['candidate']==candidate else 1
                    entry['candidate']=candidate
                    pending_candidates.add(candidate)
                    if entry['candidate_samples']>=2:self.bindings[(gpu,candidate)]=entry['key']
                else:
                    entry['candidate']=None;entry['candidate_samples']=0
            for entry in entries:
                pids=[pid for pid in processes if self.bindings.get((gpu,pid))==entry['key']]
                if entry['bound'] and not pids:
                    entry['clean']=False;entry['exclusive']=True
                entry['bound']=bool(pids)
                entry['current']=sum(processes[pid] for pid in pids)
                entry['peak']=max(entry['peak'],entry['current'])
                if pids:entry['samples']+=1
                if not entry['exclusive']:
                    entry['reservation']=max(entry['reservation'],math.ceil(entry['peak']*self.factor))
                for pid in pids:
                    key=(gpu,pid);self.process_peaks[key]=max(self.process_peaks.get(key,0),processes[pid])
            self.external[gpu]={pid for pid in processes if self.bindings.get((gpu,pid)) not in self.active}
            if self.external[gpu]-pending_candidates:
                for entry in entries:entry['clean']=False
            for entry in entries:
                entry['attribution_complete']=not bool(self.external[gpu])
                if entry['attribution_complete']:self.check_cycle(entry,device)

    def choose(self,job):
        if not self.valid or self.snapshot is None or len(self.active)>=self.max_workers:return None
        if time.monotonic()-self.snapshot['at']>max(30,self.interval*3):return None
        estimate=self.estimate(job);candidates=[]
        for gpu in self.gpus:
            device=self.snapshot['devices'][gpu]
            entries=[entry for entry in self.active.values() if entry['gpu']==gpu]
            if self.external.get(gpu) or len(entries)>=self.slots:continue
            if any(not entry['bound'] or entry['exclusive'] for entry in entries):continue
            if entries and (estimate is None or self.utilization and device['util']>=self.utilization):continue
            extra=sum(max(0,entry['reservation']-entry['current']) for entry in entries)
            available=device['free']-self.headroom-extra
            if available<=0:continue
            # Unknown or oversized estimates can calibrate exclusively, never block forever.
            if not entries or estimate is not None and estimate<=available:
                candidates.append((len(entries),-available,gpu))
        return min(candidates)[2] if candidates else None

    def reserve(self,job,gpu):
        key=job['key']
        if key in self.active:raise ValueError('One execution owner per complete task is required')
        estimate=self.estimate(job);device=self.snapshot['devices'][gpu]
        exclusive=estimate is None or estimate>device['free']-self.headroom
        self.active[key]={'key':key,'gpu':gpu,'pid':None,'model':key[0],
                          'batch_size':int(job['batch_size']),'total_length':int(job['total_length']),
                          'reservation':max(0,device['free']-self.headroom) if exclusive else estimate,
                          'exclusive':exclusive,'bound':False,'attribution_complete':False,'current':0,'peak':0,'samples':0,'clean':True,
                          'baseline':set(self.snapshot['processes'].get(gpu,{})),
                          'candidate':None,'candidate_samples':0,'completed_cycles':0,'log_tail':b'',
                          'log_path':str(job.get('log_path',Path(job['work'])/'model.log')),
                          'log_cursor':Path(job.get('log_path',Path(job['work'])/'model.log')).stat().st_size
                                       if Path(job.get('log_path',Path(job['work'])/'model.log')).exists() else 0}

        self.active[key]['log_start']=self.active[key]['log_cursor']

    def invalidate(self,entry):
        key=(entry['model'],entry['batch_size'],(entry['total_length']-1)//self.bucket)
        self.profiles=[item for item in self.profiles if
                       (item['model'],item['batch_size'],(item['total_length']-1)//self.bucket)!=key]
        for current in self.active.values():
            if (current['model'],current['batch_size'],(current['total_length']-1)//self.bucket)==key:
                current['clean']=False;current['exclusive']=True

    def check_cycle(self,entry,device):
        if entry['model']!='rfd' or not self.calibration_designs:return
        try:
            with Path(entry['log_path']).open('rb') as handle:
                handle.seek(entry['log_cursor']);chunk=handle.read(1024*1024);entry['log_cursor']=handle.tell()
        except OSError:return
        lines=(entry['log_tail']+chunk).split(b'\n');entry['log_tail']=lines.pop()
        entry['completed_cycles']+=sum(b'Finished design in ' in line for line in lines)
        if any(b'out of memory' in line.lower() for line in lines):self.invalidate(entry)
        if (entry['clean'] and entry['bound'] and entry['samples']>=2 and entry['peak']>0
                and entry['completed_cycles']>=self.calibration_designs):
            record=next((item for item in self.profiles if item.get('owner')==list(entry['key'])),None)
            if record is None:
                record={key:entry[key] for key in ('model','batch_size','total_length')}
                record.update(provisional=True,owner=list(entry['key']),peak_mib=entry['peak'])
                self.profiles.append(record)
            else:record['peak_mib']=max(record['peak_mib'],entry['peak'])
            estimate=math.ceil(entry['peak']*self.factor)
            entry['reservation']=estimate
            entry['exclusive']=estimate>device['free']+entry['current']-self.headroom

    def finish(self,job,code,oom=False):
        entry=self.active.pop(job['key'])
        try:
            with Path(entry['log_path']).open('rb') as handle:
                handle.seek(entry['log_start']);tail=b''
                while True:
                    chunk=handle.read(1024*1024)
                    if not chunk:break
                    oom=oom or b'out of memory' in (tail+chunk).lower()
                    tail=chunk[-64:]
        except OSError:pass
        changed=int(job['batch_size'])!=entry['batch_size']
        self.profiles=[item for item in self.profiles if item.get('owner')!=list(entry['key'])]
        if code!=0 or oom or changed:self.invalidate(entry)
        if code==0 and not oom and not changed and entry['clean'] and entry['attribution_complete'] and entry['samples']>=2 and entry['peak']>0:
            profile={key:entry[key] for key in ('model','batch_size','total_length')}
            profile.update(peak_mib=entry['peak'])
            existing=next((item for item in self.profiles if not item.get('provisional') and all(item[key]==profile[key]
                           for key in ('model','batch_size','total_length'))),None)
            if existing:existing['peak_mib']=max(existing['peak_mib'],profile['peak_mib'])
            else:self.profiles.append(profile)
        self.valid=False

    def export(self):
        return {'policy':self.policy,'max_workers':self.max_workers,'profiles':self.profiles,
                'query_error':self.error,'devices':self.snapshot['devices'] if self.snapshot else {},'external_pids':{gpu:sorted(pids) for gpu,pids in self.external.items()},
                'reservations':[{**{key:value for key,value in entry.items() if key not in ('baseline','key','log_tail')},
                                 'task_id':entry['key'][1]} for entry in self.active.values()]}

    def log_processes(self,path,timestamp,stage):
        fields=['time','stage','gpu','host_pid','local_job_pid','task_id','used_MiB','process_sampled_peak_MiB',
                'job_sampled_peak_MiB','reservation_MiB','ownership']
        header=not Path(path).exists()
        with Path(path).open('a',newline='') as output:
            writer=csv.DictWriter(output,fieldnames=fields)
            if header:writer.writeheader()
            for gpu,processes in self.snapshot['processes'].items():
                for pid,memory in processes.items():
                    owner=self.bindings.get((gpu,pid));entry=self.active.get(owner)
                    writer.writerow(dict(time=timestamp,stage=stage,gpu=gpu,host_pid=pid,
                        local_job_pid=entry['pid'] if entry else '',task_id=owner[1] if entry else '',
                        used_MiB=memory,process_sampled_peak_MiB=self.process_peaks.get((gpu,pid),memory),
                        job_sampled_peak_MiB=entry['peak'] if entry else '',
                        reservation_MiB=entry['reservation'] if entry else '',ownership='owned' if entry else 'external'))

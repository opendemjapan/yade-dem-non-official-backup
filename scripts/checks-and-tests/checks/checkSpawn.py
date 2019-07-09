from  mpi4py  import  MPI
import sys
import os
sys.stderr.write=sys.stdout.write
nprocs=20

def  main ():
    comm = MPI.COMM_WORLD
    iComm=comm.Get_parent()
    mergedComm=None

    if iComm==MPI.COMM_NULL: #master
        rank = comm.Get_rank ()
        print("running ",__file__, "checkSpawn.py") 
        iComm=MPI.COMM_SELF.Spawn(__file__ , args=["checkSpawn.py"],maxprocs=nprocs)
        mergedComm=iComm.Merge()
        print("spawned")
        status = MPI.Status()
        try:
            for k in range(1,nprocs+1):
                rk=mergedComm.recv(source=MPI.ANY_SOURCE, status=status)
        except: 
            print("Yade's spawn failed",sys.exc_info())
            raise YadeCheckError("Yade's spawn failed")
        print("spawn success")
        mergedComm.Barrier()
    else:
        mergedComm = iComm.Merge()
        print("I am newly  spawned with local rank=",MPI.COMM_WORLD.Get_rank()," / ",MPI.COMM_WORLD.Get_size(),"and global rank ",mergedComm.Get_rank())
        rank=MPI.COMM_WORLD.Get_rank()
        mergedComm.send(obj=rank,dest=0)
        mergedComm.Barrier()
        iComm.Disconnect() 
        
main()
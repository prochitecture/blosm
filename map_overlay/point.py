"""One selected point, one cancellable metadata chain, one eventual handoff."""
from ..downloads.preview import message


class Point:
    def __init__(self, deliver, resolve=None):
        self.deliver,self.resolve = deliver,resolve
        self.generation = 0
        self.current = self.job = self.result = None
        self.status = ''
        self.retryable = False

    def attach(self, session, queue):
        self.session,self.queue = session,queue

    def cancel(self):
        self.generation += 1
        self.result = None
        self.queue.retain('point')
        if self.job:
            try:
                self.job.close()
            except Exception:
                # Provider cleanup must not prevent release of the owner queue.
                pass
            finally:
                self.job = None

    def fail(self, reason):
        self.cancel()
        self.status,self.retryable = reason,True
        self.session.invalidate()

    def select(self, point):
        self.cancel()
        self.current = point
        self.status,self.retryable = '',False
        if not point.valid():
            self.status = 'Choose a location inside the map'
        elif not self.resolve:
            self.result = point
        else:
            self.status = 'Looking up location…'
            try:
                self.job = self.resolve(point)
                self.advance(None)
            except Exception:
                self.fail('Could not look up location')
        self.session.next_poll = 0.
        self.session.invalidate()

    def advance(self, data):
        try:
            request = self.job.send(data)
        except StopIteration as finished:
            self.job = None
            if finished.value is None:
                self.fail('No match near this location')
            else:
                self.result = finished.value
            return
        except Exception:
            self.fail('Could not look up location')
            return
        key = ('point',self.generation)
        ticket = self.session.ticket(key)

        def reply(response,error):
            if key[1]!=self.generation or not self.session.accepts(ticket):
                return
            if error:
                self.fail(message(error))
            else:
                self.advance(response.body)

        if not self.queue.offer(key,request,reply,0):
            self.fail('Lookup unavailable')

    def handoff(self, context):
        if self.result is None or self.session.closed or not self.session.valid():
            return False
        result,self.result = self.result,None
        self.session.request_close('SELECTED')
        try:
            self.deliver(context,result)
        except Exception:
            from ..viewport.session import report_error
            report_error('Could not open the selected location')
        return True

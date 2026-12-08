from collections import defaultdict
from typing import Any, Callable

class EventBus:
    def __init__(self):
        self._subs: dict[str, list[Callable[..., Any]]] = defaultdict(list)

    def subscribe(self, event: str, handler: Callable[..., Any]) -> None:
        self._subs[event].append(handler)

    def unsubscribe(self, event: str, handler: Callable[..., Any]) -> None:
        if handler in self._subs[event]:
            self._subs[event].remove(handler)

    def publish(self, event: str, **data: Any) -> None:
        # copy the list so a handler can unsubscribe during publish safely
        for handler in list(self._subs[event]):
            handler(**data)